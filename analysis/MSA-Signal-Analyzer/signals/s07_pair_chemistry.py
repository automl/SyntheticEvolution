"""Signal 7: which amino acids the two columns of a coupled pair exchange together.

A coupled pair can be a salt bridge that swaps its charges, a large residue
against a small one, two aromatic rings or two cysteines. Removing the
signal renames the amino acids in both columns of a pair by one shared
random permutation. The mutual information of the two columns and the
counts of both profiles stay exactly as they are; only which amino acids
meet is lost. Putting it back renames again, with the letters of the chosen
chemistries left as they are.

The pairs are the strongest of the coupling map at least SEPARATION apart,
strongest first, each column in one pair only.

A column never renames its own query letter. The permutation is shared in
this sense: the query letter of the other column is renamed like the other
column renames this one's. A pair with K and D in the query keeps its K-D
rows, and its D-K rows become two equal letters. Rows that agree with the
query in both columns cannot be removed, so the two cysteines of a query's
own disulfide stay.
"""
from __future__ import annotations

import numpy as np

from ..a3m import AMINO_ACIDS, CLASSES, Msa
from .edits import INDEX, choose, relabel
from .s00_coupling import coupling_map, sample, strongest_pairs

# The letters of a chemistry. No letter is in two; N, Q, T and P are in none.
GROUPS = {
    'charge': CLASSES['positive'] + CLASSES['negative'],
    'size': 'ILMV' + 'GAS',
    'aromatic': CLASSES['aromatic'],
    'cysteine': 'C',
}
PARAMETERS = {
    # Share of the pairs, strongest first, that can get their chemistry back. The others stay as removed.
    'pair_fraction': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of those pairs in which the letters of a chemistry keep their meaning.
    # A pair that keeps all four is as in the real MSA.
    'charge_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    'size_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    'aromatic_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    'cysteine_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
}
SEPARATION = 3


def _letters(letters: str) -> np.ndarray:
    return np.array([AMINO_ACIDS.index(letter) for letter in letters])


def _meet(first: str, second: str) -> np.ndarray:
    """(20, 20) the combinations of a letter of ``first`` with one of ``second``, in either order."""
    table = np.zeros((20, 20), dtype=bool)
    table[np.ix_(_letters(first), _letters(second))] = True
    return table | table.T


MEMBERS = {name: _letters(letters) for name, letters in GROUPS.items()}
NEUTRAL = np.setdiff1d(np.arange(20), np.concatenate(list(MEMBERS.values())))
# The combinations that make a chemistry: opposite charges, large with small, two rings, two cysteines.
COMBINATIONS = {
    'charge': _meet(CLASSES['positive'], CLASSES['negative']),
    'size': _meet('ILMV', 'GAS'),
    'aromatic': _meet(CLASSES['aromatic'], CLASSES['aromatic']),
    'cysteine': _meet('C', 'C'),
}


def _pairs(residues: np.ndarray) -> np.ndarray:
    """(pairs, 2) the strongest coupled pairs, strongest first, every column in at most one."""
    coupling = coupling_map(residues)
    used = np.zeros(len(coupling), dtype=bool)
    chosen = []
    for i, j in strongest_pairs(coupling, len(coupling) if coupling.any() else 0, SEPARATION):
        if not used[i] and not used[j]:
            used[[i, j]] = True
            chosen.append((i, j))
    return np.array(chosen, dtype=int).reshape(-1, 2)


def recover(msa: Msa, context=None) -> dict:
    """Per chemistry how much more often its combinations occur than the two profiles alone give.

    The share of the rows of a pair with such a combination, minus the share
    expected from independent columns, as the mean over the pairs.
    """
    residues = msa.residues[sample(msa)]
    pairs = _pairs(residues)
    if not len(pairs):
        return {name: 0.0 for name in GROUPS}
    first, second = INDEX[residues[:, pairs[:, 0]]], INDEX[residues[:, pairs[:, 1]]]
    both = (first >= 0) & (second >= 0)
    cell = (np.arange(len(pairs)) * 400 + first * 20 + second)[both]
    joint = np.bincount(cell, minlength=len(pairs) * 400).reshape(len(pairs), 20, 20)
    joint = joint / np.maximum(joint.sum(axis=(1, 2), keepdims=True), 1)
    excess = joint - joint.sum(axis=2)[:, :, None] * joint.sum(axis=1)[:, None, :]
    return {name: float(excess[:, combinations].sum(axis=1).mean()) for name, combinations in COMBINATIONS.items()}


def _query_index(msa: Msa) -> np.ndarray:
    index = INDEX[msa.residues[0]]
    if (index < 0).any():
        raise ValueError('The query holds letters other than the 20 amino acids')
    return index


def _rename(table: np.ndarray, renamed: np.ndarray, pair, query, rng):
    """Permute ``renamed`` in the table of the first column; the second column gets the same, mirrored.

    Mirrored: with the two query letters of the pair exchanged before and after.
    """
    first = np.arange(20)
    first[renamed] = rng.permutation(renamed)
    mirror = np.arange(20)
    mirror[query[pair]] = query[pair[::-1]]
    table[pair[0]], table[pair[1]] = first, mirror[first[mirror]]


def remove(msa: Msa, context, rng):
    pairs = _pairs(msa.residues[1:])
    query = _query_index(msa)
    tables = np.tile(np.arange(20), (msa.columns, 1))
    for pair in pairs:
        _rename(tables, np.setdiff1d(np.arange(20), query[pair[0]]), pair, query, rng)
    return Msa(relabel(msa.residues, tables), msa.deletions.copy()), dict(permutation=tables, pairs=pairs)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    removal, pairs = state['permutation'], state['pairs']
    if len(removal) != baseline.columns:
        raise ValueError('The baseline does not have the columns of the removed signal')
    pairs = pairs[:int(round(parameters['pair_fraction'] * len(pairs)))]
    keeps = {name: choose(len(pairs), parameters[f'{name}_fidelity'], rng) for name in GROUPS}
    query = _query_index(baseline)
    # What a real letter becomes; composed below with the undoing of the removal.
    renaming = np.tile(np.arange(20), (baseline.columns, 1))
    tables = renaming.copy()
    for number, pair in enumerate(pairs):
        lost = [MEMBERS[name] for name in GROUPS if not keeps[name][number]]
        if lost:
            loose = np.concatenate(lost + [NEUTRAL])
            # The other column's query letter only if neither query letter belongs to a kept chemistry.
            fixed = query[pair[0]] if np.isin(query[pair], loose).all() else query[pair]
            _rename(renaming, np.setdiff1d(loose, fixed), pair, query, rng)
        for column in pair:
            tables[column, removal[column]] = renaming[column]
    return Msa(relabel(baseline.residues, tables), baseline.deletions.copy())
