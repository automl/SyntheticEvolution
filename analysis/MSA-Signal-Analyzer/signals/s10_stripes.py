"""Signal 10: coupled pairs that line up in the coupling map.

A stripe is a run of coupled pairs along a diagonal, (i, j), (i+1, j+1), ...
(a helix band, a parallel strand pair), or along an antidiagonal, (i, j),
(i+1, j-1), ... (an antiparallel strand pair). The coupled pairs are the
strongest of the map at least SEPARATION apart, as many as columns.

Removing the signal takes the two columns of every stripe pair from
different real rows, and keeps the two columns of every other coupled pair
in the same real row where that is possible (see ``s00_coupling``). Putting
it back does the same with the kept stripes left together. Couplings cannot
be moved to other column pairs by rearranging columns, so a stripe is only
kept, shortened or left out; it is not shifted or flipped.
"""
from __future__ import annotations

import numpy as np

from ..a3m import Msa
from .edits import choose
from .s00_coupling import coupling_map, sample, sources, strongest_pairs

PARAMETERS = {
    # Share of the stripes that are kept.
    'stripe_fraction': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of the pairs of a kept stripe that are kept: one run, starting at a random pair.
    'stripe_length': dict(lower=0.0, upper=1.0, real=1.0),
    # Which stripes the fraction applies to: 0.5 all, 1 only antidiagonal, 0 only diagonal ones.
    'orientation': dict(lower=0.0, upper=1.0, real=0.5),
}
SEPARATION = 3      # closer pairs do not count as coupled here
LENGTH = 3          # pairs a stripe has at least
STEP = 2            # positions between two neighbours of a stripe at most: one pair may be missing


def _runs(pairs: np.ndarray, antidiagonal: bool) -> np.ndarray:
    """Per pair the number of its run along its diagonal or antidiagonal; runs are numbered from 0."""
    line = pairs[:, 0] + pairs[:, 1] if antidiagonal else pairs[:, 1] - pairs[:, 0]
    order = np.lexsort((pairs[:, 0], line))
    new = np.ones(len(pairs), dtype=bool)
    new[1:] = (np.diff(line[order]) != 0) | (np.diff(pairs[order, 0]) > STEP)
    run = np.empty(len(pairs), dtype=int)
    run[order] = np.cumsum(new) - 1
    return run


def find_stripes(pairs: np.ndarray):
    """Per pair its stripe (-1: none), and per stripe whether it is antidiagonal.

    A pair in a diagonal and an antidiagonal run belongs to the diagonal one.
    """
    stripe = np.full(len(pairs), -1)
    orientation = []
    for antidiagonal in (False, True):
        left = np.flatnonzero(stripe < 0)
        run = _runs(pairs[left], antidiagonal)
        for name in np.flatnonzero(np.bincount(run, minlength=1) >= LENGTH):
            stripe[left[run == name]] = len(orientation)
            orientation.append(antidiagonal)
    return stripe, np.array(orientation, dtype=bool)


def _coupled(residues: np.ndarray) -> np.ndarray:
    coupling = coupling_map(residues)
    return strongest_pairs(coupling, len(coupling) if coupling.any() else 0, SEPARATION)


def recover(msa: Msa, context=None) -> dict:
    """How many stripes there are, how long, and the share of the coupled pairs in them."""
    stripe, antidiagonal = find_stripes(_coupled(msa.residues[sample(msa)]))
    if not len(antidiagonal):
        return dict(stripes=0.0, stripe_share=0.0, diagonal_share=0.0, antidiagonal_share=0.0, stripe_length=0.0)
    in_antidiagonal = (stripe >= 0) & antidiagonal[stripe]
    return dict(
        stripes=float(len(antidiagonal)),
        stripe_share=float((stripe >= 0).mean()),
        diagonal_share=float(((stripe >= 0) & ~in_antidiagonal).mean()),
        antidiagonal_share=float(in_antidiagonal.mean()),
        stripe_length=float((stripe >= 0).sum() / len(antidiagonal)),
    )


def _rearrange(msa: Msa, pairs, kept, rng):
    """The MSA with the columns of the pairs not kept taken from different rows, and the rows taken."""
    source = sources(msa.rows - 1, msa.columns, pairs[kept], pairs[~kept], rng)
    result = msa.copy()
    result.residues[1:] = np.take_along_axis(msa.residues[1:], source, axis=0)
    result.deletions[1:] = np.take_along_axis(msa.deletions[1:], source, axis=0)
    return result, source


def remove(msa: Msa, context, rng):
    pairs = _coupled(msa.residues[1:])
    stripe, antidiagonal = find_stripes(pairs)
    baseline, source = _rearrange(msa, pairs, stripe < 0, rng)
    return baseline, dict(source=source.astype(np.min_scalar_type(msa.rows)), pairs=pairs, stripe=stripe,
                          antidiagonal=antidiagonal)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    source, pairs, stripe, antidiagonal = (state[key] for key in ('source', 'pairs', 'stripe', 'antidiagonal'))
    if source.shape != (baseline.rows - 1, baseline.columns):
        raise ValueError('The baseline does not have the rows and columns of the removed signal')
    real = baseline.copy()
    np.put_along_axis(real.residues[1:], source.astype(np.intp), baseline.residues[1:], axis=0)
    np.put_along_axis(real.deletions[1:], source.astype(np.intp), baseline.deletions[1:], axis=0)
    chosen = choose(len(antidiagonal), parameters['stripe_fraction'], rng,
                    bias_to=antidiagonal, bias=parameters['orientation'])
    kept = stripe < 0
    for name in np.flatnonzero(chosen):
        members = np.flatnonzero(stripe == name)
        members = members[np.argsort(pairs[members, 0])]
        length = int(round(parameters['stripe_length'] * len(members)))
        start = rng.integers(0, len(members) - length + 1)
        kept[members[start:start + length]] = True
    return _rearrange(real, pairs, kept, rng)[0]
