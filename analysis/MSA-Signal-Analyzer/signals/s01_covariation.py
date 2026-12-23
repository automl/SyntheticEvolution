"""Signal 1: which columns vary together.

Removing the signal permutes every column across the non-query rows. All
column profiles stay exact; everything between columns is lost. Putting it
back places cells that belong to one real row in one row again (see
``s00_coupling``): the columns of a kept pair take their cells from the same
real row, the columns of a pair that is not kept from different ones. The
cells that are not placed keep the order of the baseline. All pairs kept in
all rows is the real MSA, nothing kept the baseline.

Only the pairs found at removal (the strongest, and the strongest of every
column) are kept apart. Any other two columns that happen to take the same
real row are coupled as in the real MSA; those pairs are the weak ones.
"""
from __future__ import annotations

import numpy as np

from ..a3m import Msa
from .edits import choose
from .s00_coupling import LONG, coupling_map, sample, sources, strongest_pairs

PARAMETERS = {
    # Multiplier on the coupling of every kept pair. A pair is coupled in
    # sqrt(strength) of the carrying rows (each of its columns is placed in
    # strength ** 0.25 of them, drawn per cell), and its mutual information
    # falls about with the square of that share.
    'strength': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of the coupled pairs that are kept, strongest first.
    'pair_fraction': dict(lower=0.0, upper=1.0, real=1.0),
    # 1: every kept pair as strong as it is. 0: the pairs above the median kept
    # pair are weakened towards its strength.
    'strength_spread': dict(lower=0.0, upper=1.0, real=1.0),
    # Which of those pairs stay: 0.5 all, 1 only those at least LONG apart, 0 only the closer ones.
    'range_balance': dict(lower=0.0, upper=1.0, real=0.5),
    # Share of the rows that carry couplings at all.
    'row_penetrance': dict(lower=0.0, upper=1.0, real=1.0),
}


def recover(msa: Msa, context=None) -> dict:
    """How strong, how many and how far apart the coupled pairs are.

    The strengths are the mean coupling of the strongest pairs (as many as
    columns) of one half of the rows, read in the other half. Without
    couplings the choice says nothing about the other half, and they are 0.
    """
    rows = sample(msa)
    first, second = coupling_map(msa.residues[rows[0::2]]), coupling_map(msa.residues[rows[1::2]])
    i, j = np.triu_indices(msa.columns, k=1)
    first, second = first[i, j], second[i, j]
    if not first.any():
        return dict(strength=0.0, strength_long=0.0, strength_short=0.0, reproducible=0.0, spread=0.0)

    def strength(group):
        if not group.any():
            return 0.0
        a, b = first[group], second[group]
        top = min(msa.columns, len(a))
        return float((b[np.argsort(-a)[:top]].mean() + a[np.argsort(-b)[:top]].mean()) / 2)

    mean = (first + second) / 2
    top = np.sort(mean)[-msa.columns:]
    return dict(
        strength=strength(np.ones(len(i), dtype=bool)),
        strength_long=strength(j - i >= LONG),
        strength_short=strength(j - i < LONG),
        # Share of the strongest pairs of one half that are among the strongest of the other.
        reproducible=float(np.isin(np.argsort(-first)[:msa.columns], np.argsort(-second)[:msa.columns]).mean()),
        # Standard deviation over mean of the strongest pairs.
        spread=float(top.std() / top.mean()) if top.mean() > 0 else 0.0,
    )


def _shuffle(msa: Msa, rng):
    """Every column permuted across the non-query rows, and where every real cell went.

    ``order[r, c]`` is the non-query row of the result that holds the real
    cell of non-query row ``r`` in column ``c``.
    """
    order = np.argsort(rng.random((msa.rows - 1, msa.columns)), axis=0)
    result = msa.copy()
    np.put_along_axis(result.residues[1:], order, msa.residues[1:], axis=0)
    np.put_along_axis(result.deletions[1:], order, msa.deletions[1:], axis=0)
    return result, order.astype(np.min_scalar_type(msa.rows))


def _place(shuffled: Msa, order: np.ndarray, source: np.ndarray) -> Msa:
    """Cell (r, c) becomes the real cell of row ``source[r, c]``; -1 leaves it open.

    The cells of a column that are not asked for fill its open rows in the
    order they have in ``shuffled``.
    """
    take = np.empty(order.shape, dtype=np.intp)
    for column in range(shuffled.columns):
        placed = source[:, column] >= 0
        left = np.ones(len(order), dtype=bool)
        left[source[placed, column]] = False
        take[placed, column] = order[source[placed, column], column]
        take[~placed, column] = np.sort(order[left, column])
    result = shuffled.copy()
    result.residues[1:] = np.take_along_axis(shuffled.residues[1:], take, axis=0)
    result.deletions[1:] = np.take_along_axis(shuffled.deletions[1:], take, axis=0)
    return result


def remove(msa: Msa, context, rng):
    coupling = coupling_map(msa.residues[1:])
    # The strongest pairs, and for every column its strongest pair: all pairs kept puts every column back.
    np.fill_diagonal(coupling, -np.inf)
    partner = np.sort(np.stack([np.arange(msa.columns), coupling.argmax(axis=1)], axis=1), axis=1)
    pairs = np.unique(np.concatenate([strongest_pairs(coupling, msa.columns), partner]), axis=0)
    strength = coupling[pairs[:, 0], pairs[:, 1]]
    strongest_first = np.argsort(-strength, kind='stable')
    baseline, order = _shuffle(msa, rng)
    return baseline, dict(order=order, pairs=pairs[strongest_first], coupling=strength[strongest_first])


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    order, pairs, coupling = state['order'], state['pairs'], state['coupling']
    if order.shape != (baseline.rows - 1, baseline.columns):
        raise ValueError('The baseline does not have the rows and columns of the removed signal')
    far = pairs[:, 1] - pairs[:, 0] >= LONG
    balance = parameters['range_balance']
    kept = np.arange(len(pairs)) < int(round(parameters['pair_fraction'] * len(pairs)))
    for group, share in ((far, min(1.0, 2 * balance)), (~far, min(1.0, 2 * (1 - balance)))):
        members = np.flatnonzero(kept & group)
        kept[members[int(round(share * len(members))):]] = False
    # Share of the carrying rows in which a column is placed. A pair is coupled
    # in the product of the shares of its two columns, and its information falls
    # about with the square of that: hence the fourth roots.
    share = np.zeros(baseline.columns)
    if kept.any():
        level = max(np.median(coupling[kept]), 1e-9)
        weakened = (level / np.maximum(coupling[kept], level)) ** (0.25 * (1 - parameters['strength_spread']))
        share[pairs[kept]] = 1.0
        np.minimum.at(share, pairs[kept], weakened[:, None])    # the strongest pair of a column decides
    share *= parameters['strength'] ** 0.25
    source = sources(len(order), baseline.columns, pairs[kept], pairs[~kept], rng)
    carrying = choose(len(order), parameters['row_penetrance'], rng)
    source[~(carrying[:, None] & (rng.random(order.shape, dtype=np.float32) < share))] = -1
    return _place(baseline, order, source)
