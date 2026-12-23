"""From category numbers to what a trial reports.

There is no loss toward a target. A prediction is compared with the
real-MSA predictions of its target (the reference):

1. ``raw``: the 11 category numbers against the reference predictions.
2. ``z``: the same in noise units, the spread the reference predictions show
   among themselves.
3. ``e``: the specific response. The part of ``z`` that the overall quality
   of the prediction explains is subtracted; the quality pattern comes from
   the depth series (the real MSA, randomly subsampled).

A trial reports ``score = 1 - SNR / (1 + SNR)``: the specific response over
the spread between its own predictions, and 1.0 when the fold is lost.
"""
from __future__ import annotations

import json
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .features import analyzer
from .features.categories import NAMES, categories

QUALITY = NAMES[0]          # 'global': the axis the quality pattern is read along
SPECIFIC = NAMES[1:]
# Smallest noise unit per category, so a category that never moves between
# the reference predictions does not turn every change into an infinite z.
FLOOR = dict(
    zip(NAMES, (0.005, 0.01, 0.1, 0.01, 0.005, 0.005, 0.005, 0.02, 0.02, 0.5, 0.05)))


@dataclass
class Reference:
    clouds: list    # the real-MSA predictions of the target
    unit: dict      # category -> [mean, sd] among the reference predictions
    curves: dict    # category -> [x, y]: z of the category over z of 'global' along the depth series

    def describe(self, cloud) -> dict:
        """``tm``, ``raw``, ``z`` and ``e`` of one prediction."""
        raw = categories(cloud, self.clouds)
        z = {name: (raw[name] - self.unit[name][0]) / self.unit[name][1] for name in NAMES}
        e = {name: z[name] - float(np.interp(z[QUALITY], *self.curves[name])) for name in SPECIFIC}
        e[QUALITY] = z[QUALITY]
        return dict(tm=raw['tm'], raw={name: raw[name] for name in NAMES}, z=z, e=e)

    def save(self, directory) -> None:
        directory = Path(directory)
        (directory / 'clouds').mkdir(parents=True, exist_ok=True)
        for index, cloud in enumerate(self.clouds):
            analyzer.save(cloud, directory / 'clouds' / f'{index:02d}.npz')
        (directory / 'reference.json').write_text(json.dumps(dict(unit=self.unit, curves=self.curves), indent=2))

    @classmethod
    def load(cls, directory) -> 'Reference':
        directory = Path(directory)
        numbers = json.loads((directory / 'reference.json').read_text())
        clouds = [analyzer.load(path) for path in sorted((directory / 'clouds').glob('*.npz'))]
        return cls(clouds, numbers['unit'], numbers['curves'])


def noise_unit(clouds) -> dict:
    """Mean and spread of every category when each reference prediction is compared with the others."""
    if len(clouds) < 3:
        raise ValueError('The noise unit needs at least three reference predictions')
    rows = [categories(cloud, clouds[:index] + clouds[index + 1:]) for index, cloud in enumerate(clouds)]
    unit = {}
    for name in NAMES:
        values = np.array([row[name] for row in rows])
        if np.isnan(values).all():
            unit[name] = [0.0, FLOOR[name]]     # e.g. no samples: the category stays NaN anyway
        else:
            unit[name] = [float(np.nanmean(values)), max(float(np.nanstd(values, ddof=1)), FLOOR[name])]
    return unit


def build_reference(clouds, depth_series) -> Reference:
    """The reference of a target from its real-MSA predictions and its depth series.

    ``depth_series`` holds one list of clouds per depth. Each depth gives one
    point of the quality pattern: the mean z of every category against the
    mean z of 'global'. The reference predictions are the point (0, 0).
    """
    unit = noise_unit(clouds)
    reference = Reference(clouds, unit, {name: [[0.0], [0.0]] for name in SPECIFIC})
    points = [{name: 0.0 for name in NAMES}]
    for depth in depth_series:
        described = [reference.describe(cloud)['z'] for cloud in depth]
        points.append({name: float(np.nanmean([z[name] for z in described])) for name in NAMES})
    points.sort(key=lambda point: point[QUALITY])
    x = [point[QUALITY] for point in points]
    reference.curves = {name: [x, [0.0 if np.isnan(point[name]) else point[name] for point in points]]
                        for name in SPECIFIC}
    return reference


def trial_score(described, fold_tm: float) -> dict:
    """What a trial reports, from its described predictions.

    ``mean`` and ``spread`` of the specific response per category, ``snr`` per
    category (|mean| over the spread, which counts at least one noise unit),
    their mean over the specific categories, whether the fold is preserved,
    and the score.
    """
    e = np.array([[run['e'][name] for name in NAMES] for run in described], dtype=float)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)     # a category that is NaN in every prediction
        mean = np.nanmean(e, axis=0)
        spread = np.nanstd(e, axis=0, ddof=1) if len(e) > 1 else np.zeros(len(NAMES))
    snr = np.abs(mean) / np.maximum(np.nan_to_num(spread), 1.0)
    specific = snr[1:][~np.isnan(snr[1:])]
    overall = float(specific.mean()) if len(specific) else 0.0
    tm = float(np.median([run['tm'] for run in described]))
    fold = tm >= fold_tm

    def table(values):
        return {name: (None if np.isnan(value) else float(value)) for name, value in zip(NAMES, values)}

    return dict(
        score=1.0 - overall / (1.0 + overall) if fold else 1.0,
        snr=overall, fold=bool(fold), tm=tm,
        mean=table(mean), spread=table(spread), snr_by_category=table(snr),
    )
