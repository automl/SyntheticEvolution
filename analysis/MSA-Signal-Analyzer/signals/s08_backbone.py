"""Signal 8: columns that dictate the backbone (Gly, Pro, and stretches free of Pro).

A Gly column holds Gly in more than 90 percent of the residues of its
non-query rows, a Pro column the same for Pro. A Pro-free stretch is a run of
at least 5 columns with less than 1 percent Pro each.

Removing the signal exchanges two letters per column, the same in every
non-query row: Gly and Ala in a Gly column, Pro and Ala in a Pro column, and
in every column of a Pro-free stretch Pro and the letter whose share comes
closest to the Pro share of the whole MSA (never Gly or the query's letter).
Putting it back undoes the exchange in the chosen columns and stretches.

An exchange is a relabeling, so gaps, deletions, the entropy of every column,
the mutual information between columns and the identity between any two
non-query rows stay exactly as they are. Collateral: the rows no longer
agree with a Gly or Pro of the query in its Gly and Pro columns, and in a
Pro-free stretch one letter per column loses its meaning (it becomes Pro),
which moves the class tolerance and the hydrophobic profile there.

Limits: a column gets at most twice the Pro share of the MSA, more only if
all its other letters are above that. A stretch column stays free of Pro
when its closest letter is below 1 percent, and in an MSA of a few rows,
where one cell is already more than twice the Pro share, the stretches stay
as they are. A Gly column inside a stretch gets no Pro.
"""
from __future__ import annotations

import numpy as np

from ..a3m import AMINO_ACIDS, GAP, Msa
from .edits import INDEX, LETTERS, choose, relabel

PARAMETERS = {
    # Share of the Gly columns that keep Gly, and of the Pro columns that keep Pro.
    'glycine_retention': dict(lower=0.0, upper=1.0, real=1.0),
    'proline_retention': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of the Pro-free stretches that stay free of Pro.
    'proline_exclusion': dict(lower=0.0, upper=1.0, real=1.0),
}
CONSERVED = 0.9     # share of Gly (Pro) among the residues of a Gly (Pro) column
PRO_FREE = 0.01     # share of Pro below which a column is free of Pro
MIN_STRETCH = 5     # columns
GLY, PRO, ALA = (AMINO_ACIDS.index(letter) for letter in 'GPA')


def _shares(msa: Msa, letters=LETTERS) -> np.ndarray:
    """(columns, letters) share of each letter among the residues of the non-query rows."""
    residues = msa.residues[1:]
    total = np.maximum((residues != GAP).sum(axis=0), 1)
    return np.stack([(residues == letter).sum(axis=0) / total for letter in letters], axis=1)


def _stretches(proline: np.ndarray, msa: Msa) -> np.ndarray:
    """Per column the number of its Pro-free stretch, -1 outside of them."""
    free = (proline < PRO_FREE) & (msa.residues[1:] != GAP).any(axis=0)
    edges = np.flatnonzero(np.diff(np.concatenate([[False], free, [False]]).astype(int)))
    stretch = np.full(msa.columns, -1)
    count = 0
    for start, end in zip(edges[::2], edges[1::2]):
        if end - start >= MIN_STRETCH:
            stretch[start:end] = count
            count += 1
    return stretch


def recover(msa: Msa, context=None) -> dict:
    """Shares of the columns that are Gly columns, Pro columns, and inside a Pro-free stretch."""
    shares = _shares(msa, LETTERS[[GLY, PRO]])
    return dict(
        glycine_columns=float((shares[:, 0] > CONSERVED).mean()),
        proline_columns=float((shares[:, 1] > CONSERVED).mean()),
        proline_free=float((_stretches(shares[:, 1], msa) >= 0).mean()),
    )


def _exchanges(glycine, proline, partner) -> np.ndarray:
    """Per column the renaming that exchanges Gly or Pro with Ala, and Pro with ``partner`` (-1: not)."""
    tables = np.tile(np.arange(20), (len(partner), 1))
    for columns, first, second in ((np.flatnonzero(glycine), GLY, ALA), (np.flatnonzero(proline), PRO, ALA),
                                   (np.flatnonzero(partner >= 0), PRO, partner[partner >= 0])):
        tables[columns, first] = second
        tables[columns, second] = first
    return tables


def remove(msa: Msa, context, rng):
    query = INDEX[msa.residues[0]]
    if (query < 0).any():
        raise ValueError('The query holds letters other than the 20 amino acids')
    shares = _shares(msa)
    glycine, proline = shares[:, GLY] > CONSERVED, shares[:, PRO] > CONSERVED
    stretch = _stretches(shares[:, PRO], msa)
    stretch[glycine] = -1
    residues = msa.residues[1:]
    background = (residues == LETTERS[PRO]).sum() / max((residues != GAP).sum(), 1)
    # The letter Pro changes places with. A share above twice the background is further away
    # than a letter the column lacks.
    distance = np.abs(shares - background)
    distance[:, [GLY, PRO]] = np.inf
    distance[np.arange(msa.columns), query] = np.inf
    partner = np.where(stretch >= 0, distance.argmin(axis=1), -1)
    state = dict(glycine=glycine, proline=proline, stretch=stretch, partner=partner)
    return Msa(relabel(msa.residues, _exchanges(glycine, proline, partner)), msa.deletions.copy()), state


def _some(members: np.ndarray, share: float, rng) -> np.ndarray:
    """``members`` (a boolean mask) with only ``share`` of its items left."""
    chosen = np.zeros(len(members), dtype=bool)
    where = np.flatnonzero(members)
    chosen[where[choose(len(where), share, rng)]] = True
    return chosen


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    stretch = state['stretch']
    if len(stretch) != baseline.columns:
        raise ValueError('The baseline does not have the columns of the removed signal')
    glycine = _some(state['glycine'], parameters['glycine_retention'], rng)
    proline = _some(state['proline'], parameters['proline_retention'], rng)
    # Index -1 (no stretch) reads the False at the end.
    free = np.append(choose(stretch.max() + 1, parameters['proline_exclusion'], rng), False)[stretch]
    # An exchange undoes itself.
    tables = _exchanges(glycine, proline, np.where(free, state['partner'], -1))
    return Msa(relabel(baseline.residues, tables), baseline.deletions.copy())
