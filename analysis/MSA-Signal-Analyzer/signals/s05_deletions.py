"""Signal 5: the deletion counts (lengths of the lowercase runs of an a3m).

AF3 sees an insertion only as the number of lowercase letters before a
column. Removing the signal sets every count to zero and changes nothing
else, so this space has no collateral. The parameters are relative to the
real MSA: all at their ``real`` value give the real counts back exactly.
"""
from __future__ import annotations

import numpy as np

from ..a3m import Msa
from .edits import choose, stochastic_round

PARAMETERS = {
    # Multiplier on every count. AF3 feeds arctan(count / 3), so large values saturate.
    'mean_scale': dict(lower=0.0, upper=10.0, real=1.0),
    # Spread of the lengths among the rows that carry an insertion at a column.
    # 0: all at that column's mean length; 1: the real spread; above: exaggerated.
    'variance_scale': dict(lower=0.0, upper=10.0, real=1.0),
    # Share of the columns with insertions that keep them.
    'position_fraction': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of the rows that may carry insertions.
    'row_fraction': dict(lower=0.0, upper=1.0, real=1.0),
}


def recover(msa: Msa, context=None) -> dict:
    counts = msa.deletions[1:].astype(float)
    carried = counts > 0
    if not carried.any():
        return dict(mean_length=0.0, carrier_length=0.0, length_spread=0.0,
                    position_fraction=0.0, row_fraction=0.0)
    columns = carried.any(axis=0)
    mean = _carrier_mean(counts)
    spread = np.sqrt((np.where(carried, counts - mean, 0) ** 2).sum(axis=0)[columns] / carried.sum(axis=0)[columns])
    return dict(
        mean_length=float(counts.mean()),               # over all cells
        carrier_length=float(counts[carried].mean()),   # over the cells with an insertion
        length_spread=float(spread.mean()),             # between the carriers of a column
        position_fraction=float(columns.mean()),
        row_fraction=float(carried.any(axis=1).mean()),
    )


def _carrier_mean(counts) -> np.ndarray:
    """Per column the mean length among the rows that carry an insertion there."""
    return counts.sum(axis=0) / np.maximum((counts > 0).sum(axis=0), 1)


def remove(msa: Msa, context, rng):
    return Msa(msa.residues.copy(), np.zeros_like(msa.deletions)), dict(deletions=msa.deletions.copy())


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    real = state['deletions']
    if real.shape != baseline.deletions.shape:
        raise ValueError('The baseline does not have the rows and columns of the removed deletions')
    counts = real[1:].astype(float)
    mean = _carrier_mean(counts)
    spread = np.sqrt(parameters['variance_scale']) * (counts - mean)
    counts = np.where(counts > 0, np.maximum(mean + spread, 0), 0)
    counts = stochastic_round(counts * parameters['mean_scale'], rng)
    with_insertions = np.flatnonzero(real[1:].any(axis=0))
    kept = with_insertions[choose(len(with_insertions), parameters['position_fraction'], rng)]
    columns = np.zeros(counts.shape[1], dtype=bool)
    columns[kept] = True
    rows = choose(counts.shape[0], parameters['row_fraction'], rng)
    counts *= columns[None, :] & rows[:, None]
    deletions = real.copy()
    deletions[1:] = np.minimum(counts, np.iinfo(real.dtype).max)
    return Msa(baseline.residues.copy(), deletions)
