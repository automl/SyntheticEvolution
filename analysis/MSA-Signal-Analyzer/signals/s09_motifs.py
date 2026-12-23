"""Signal 9: conserved motifs, and whether their columns stand in the query's order.

No pattern database is used. A column is conserved when at least half of its
non-query rows hold a residue and one amino acid makes up at least 70 percent
of these residues. A motif is a stretch of at least 4 columns that starts and
ends with a conserved column and never has two unconserved columns in a row
(one free position, as in G-x-G-K).

Removing the signal puts the conserved columns of every motif into a random
order, the same in every non-query row, so the conserved letters no longer
stand where the query has them. The free positions stay. Putting the signal
back orders the columns again to the chosen degree.

Whole columns move, and only inside their motif. Every row keeps its letters
and gaps outside the conserved motif columns and their number inside each
motif; the column profiles of a motif stay the same set, so the same columns
are conserved and the motifs are found again; the mutual information between
two columns moves with them, and the identity between any two non-query rows
is unchanged. Deletion counts stay where they are. Collateral: everything
that is tied to the position inside a motif, which is the agreement with the
query, the class tolerance, the place of couplings and of Gly and Pro
columns, the gap share per column and the hydrophobic pattern. A random
order leaves a column in its place by chance, about one per motif.
"""
from __future__ import annotations

import numpy as np

from ..a3m import GAP, Msa
from .edits import LETTERS

PARAMETERS = {
    # Share of the conserved motif columns that keep their place.
    'order_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    # How far the other columns move: 0 not at all, 1 anywhere in their motif.
    'displacement': dict(lower=0.0, upper=1.0, real=0.0),
}
CONSERVED = 0.7     # share of a column's residues that are its most frequent amino acid
FILLED = 0.5        # share of the non-query rows that hold a residue
MIN_LENGTH = 4      # columns
SCRAMBLED = dict(order_fidelity=0.0, displacement=1.0)


def _consensus(msa: Msa):
    """Per column the most frequent amino acid of the non-query rows, and whether the column is conserved."""
    counts = np.stack([(msa.residues[1:] == letter).sum(axis=0) for letter in LETTERS])
    filled = (msa.residues[1:] != GAP).sum(axis=0)
    conserved = (filled >= max(FILLED * (msa.rows - 1), 1)) & (counts.max(axis=0) >= CONSERVED * filled)
    return LETTERS[counts.argmax(axis=0)], conserved


def _motifs(conserved: np.ndarray) -> np.ndarray:
    """Per conserved column of a motif the number of that motif, -1 for all other columns."""
    inside = conserved.copy()
    inside[1:-1] |= conserved[:-2] & conserved[2:]
    edges = np.flatnonzero(np.diff(np.concatenate([[False], inside, [False]]).astype(int)))
    motif = np.full(len(conserved), -1)
    count = 0
    for start, end in zip(edges[::2], edges[1::2]):
        if end - start >= MIN_LENGTH:
            motif[start:end] = count
            count += 1
    motif[~conserved] = -1
    return motif


def recover(msa: Msa, context=None) -> dict:
    """How much of the MSA is motif, and how well the motifs stand in the query's order.

    ``motif_columns``: share of the columns that are conserved columns of a
    motif. ``order``: share of these whose amino acid is the query's.
    ``displacement``: for the others, the mean distance to the nearest column
    of their motif where the query holds their amino acid.
    """
    letter, conserved = _consensus(msa)
    motif = _motifs(conserved)
    if (motif < 0).all():
        return dict(motif_columns=0.0, order=0.0, displacement=0.0)
    placed = letter == msa.residues[0]
    distances = []
    for column in np.flatnonzero((motif >= 0) & ~placed):
        homes = np.flatnonzero((motif == motif[column]) & (msa.residues[0] == letter[column]))
        if len(homes):
            distances.append(np.abs(homes - column).min())
    return dict(
        motif_columns=float((motif >= 0).mean()),
        order=float(placed[motif >= 0].mean()),
        displacement=float(np.mean(distances)) if distances else 0.0,
    )


def _order(motif: np.ndarray, parameters: dict, rng) -> np.ndarray:
    """Per column the real column whose non-query rows it gets."""
    moved = np.flatnonzero((motif >= 0) & (rng.random(len(motif)) >= parameters['order_fidelity']))
    # Between the real order and a random one: the place and a random number, mixed, give the new order.
    far = parameters['displacement']
    length = np.bincount(motif[motif >= 0])[motif[moved]]
    key = (1 - far) * moved + (1 - far + far * length) * rng.random(len(moved))
    order = np.arange(len(motif))
    order[moved] = moved[np.lexsort((key, motif[moved]))]
    return order


def remove(msa: Msa, context, rng):
    motif = _motifs(_consensus(msa)[1])
    order = _order(motif, SCRAMBLED, rng)
    baseline = msa.copy()
    baseline.residues[1:] = msa.residues[1:, order]
    return baseline, dict(motif=motif, order=order)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    if len(state['motif']) != baseline.columns:
        raise ValueError('The baseline does not have the columns of the removed signal')
    # Where each real column stands in the baseline, then the new order of the real columns.
    place = np.argsort(state['order'])
    result = baseline.copy()
    result.residues[1:] = baseline.residues[1:, place[_order(state['motif'], parameters, rng)]]
    return result
