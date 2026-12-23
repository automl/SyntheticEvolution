"""Signal 3: which residue classes a column accepts.

Removing the signal renames, per column, the 19 amino acids other than the
query's by a random permutation, the same in every row. Entropy, gaps,
deletions and the mutual information between columns stay exactly as they
are; only the meaning of the letters is lost. Putting it back renames again,
with a permutation that keeps the classes of the chosen groups.

The eight classes of ``a3m.CLASSES`` form three groups with one fidelity
each. A column that keeps a group maps every class of that group onto
itself. The letters of the groups it does not keep are mixed with each
other. With all fidelities at 1 the result is the real MSA.
"""
from __future__ import annotations

import numpy as np

from ..a3m import AMINO_ACIDS, CLASS_OF, CLASSES, Msa
from .edits import INDEX, choose, relabel

GROUPS = {
    'hydrophobic': ('hydrophobic', 'aromatic'),
    'charge': ('positive', 'negative'),
    'other': ('small', 'polar', 'glycine', 'proline'),
}
PARAMETERS = {
    # Share of the columns that keep the classes of a group.
    'hydrophobic_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    'charge_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    'other_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of the columns in which a kept class also keeps its exact letters;
    # in the others the letters are shuffled inside their class.
    'identity_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    # Where the fidelities apply: 0.5 everywhere, 1 only in core columns, 0 only in surface columns.
    'core_bias': dict(lower=0.0, upper=1.0, real=0.5),
}
CLASS_MEMBERS = {name: np.array([AMINO_ACIDS.index(letter) for letter in letters])
                 for name, letters in CLASSES.items()}
GROUP_OF = np.array([next(group for group, classes in GROUPS.items() if CLASS_OF[letter] in classes)
                     for letter in AMINO_ACIDS])
CLASS_INDEX = np.array([list(CLASSES).index(CLASS_OF[letter]) for letter in AMINO_ACIDS])


def _shuffle(table, members, rng):
    table[members] = table[rng.permutation(members)]


def _query_index(msa: Msa) -> np.ndarray:
    index = INDEX[msa.residues[0]]
    if (index < 0).any():
        raise ValueError('The query holds letters other than the 20 amino acids')
    return index


def recover(msa: Msa, context=None) -> dict:
    """Share of the substitutions that stay in the query residue's class, per group and in total."""
    query = _query_index(msa)
    index = INDEX[msa.residues[1:]]
    substituted = (index >= 0) & (index != query)
    same_class = substituted & (CLASS_INDEX[np.maximum(index, 0)] == CLASS_INDEX[query])

    def share(columns):
        total = substituted[:, columns].sum()
        return float(same_class[:, columns].sum() / total) if total else 0.0

    result = dict(same_class=share(slice(None)))
    for group in GROUPS:
        result[f'same_class_{group}'] = share(GROUP_OF[query] == group)
    if context is not None and 'core' in context:
        result['same_class_core'] = share(context['core'])
        result['same_class_surface'] = share(~context['core'])
    return result


def remove(msa: Msa, context, rng):
    tables = np.tile(np.arange(20), (msa.columns, 1))
    for table, query in zip(tables, _query_index(msa)):
        _shuffle(table, np.delete(np.arange(20), query), rng)
    return Msa(relabel(msa.residues, tables), msa.deletions.copy()), dict(permutation=tables)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    removal = state['permutation']
    if len(removal) != baseline.columns:
        raise ValueError('The baseline does not have the columns of the removed signal')
    core = None if context is None else context.get('core')
    keeps = {group: choose(baseline.columns, parameters[f'{group}_fidelity'], rng,
                           bias_to=core, bias=parameters['core_bias']) for group in GROUPS}
    exact = choose(baseline.columns, parameters['identity_fidelity'], rng)
    tables = np.empty_like(removal)
    for column, query in enumerate(_query_index(baseline)):
        # What a real letter becomes; composed below with the undoing of the removal.
        table = np.arange(20)
        loose = []
        for group, classes in GROUPS.items():
            for name in classes:
                members = CLASS_MEMBERS[name][CLASS_MEMBERS[name] != query]
                if not keeps[group][column]:
                    loose.extend(members)
                elif not exact[column]:
                    _shuffle(table, members, rng)
        _shuffle(table, np.array(loose, dtype=int), rng)
        tables[column, removal[column]] = table
    return Msa(relabel(baseline.residues, tables), baseline.deletions.copy())
