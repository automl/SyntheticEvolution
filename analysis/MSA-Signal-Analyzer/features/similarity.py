"""Compare two models of the same sequence from their C-alpha coordinates."""
from __future__ import annotations

import numpy as np

from hpo.pipeline.scoring import LDDT_INCLUSION_RADIUS, LDDT_THRESHOLDS


def distances(coordinates) -> np.ndarray:
    return np.linalg.norm(coordinates[:, None] - coordinates[None], axis=-1)


def lddt(model_ca, reference_ca, pairs=None, per_residue=False):
    """lDDT-Calpha of a model against a reference, as ``hpo.pipeline.scoring.score_lddt``.

    ``pairs`` (boolean (L, L)) restricts the residue pairs that are scored.
    With ``per_residue`` the score of each residue over its own pairs is
    returned. NaN where no pair is scored.
    """
    d_reference = distances(reference_ca)
    scored = (d_reference < LDDT_INCLUSION_RADIUS) & ~np.eye(len(reference_ca), dtype=bool)
    if pairs is not None:
        scored &= pairs
    error = np.abs(distances(model_ca) - d_reference)
    passed = np.mean([error < threshold for threshold in LDDT_THRESHOLDS], axis=0) * scored
    with np.errstate(invalid='ignore', divide='ignore'):
        if per_residue:
            return passed.sum(axis=1) / scored.sum(axis=1)
        return float(passed.sum() / scored.sum()) if scored.any() else float('nan')


def superpose(mobile, target):
    """Rotation and translation that put ``mobile`` on ``target`` (Kabsch): x @ rotation + shift."""
    mobile_center, target_center = mobile.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - mobile_center).T @ (target - target_center))
    sign = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, sign]) @ vt
    return rotation, target_center - mobile_center @ rotation


def tm_score(model_ca, reference_ca) -> float:
    """TM-score of two models with the same residues, normalized by their length.

    Residue i is compared with residue i, as USalign does with ``-TMscore 5``
    (``hpo.pipeline.scoring.score_tm``). The superposition is searched as in
    the TM-score program: start from the whole chain and from windows of it,
    then repeat superposing on the residues that are already close.
    """
    length = len(model_ca)
    d0 = 1.24 * (length - 15) ** (1 / 3) - 1.8 if length > 21 else 0.5
    d_search = min(max(d0, 4.5), 8.0)
    best = 0.0
    window = length
    while True:
        for start in range(0, length - window + 1, max(window // 2, 1)):
            chosen = np.arange(start, start + window)
            for _ in range(20):
                rotation, shift = superpose(model_ca[chosen], reference_ca[chosen])
                error = np.linalg.norm(model_ca @ rotation + shift - reference_ca, axis=1)
                best = max(best, float(np.mean(1 / (1 + (error / d0) ** 2))))
                cutoff = d_search - 1
                close = np.flatnonzero(error < cutoff)
                while len(close) < 3 and length >= 3:
                    cutoff += 0.5
                    close = np.flatnonzero(error < cutoff)
                if np.array_equal(close, chosen):
                    break
                chosen = close
        if window <= 4:
            break
        window = max(window // 2, 4)
    return best
