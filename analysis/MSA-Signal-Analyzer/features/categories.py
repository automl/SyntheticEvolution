"""Differences between two feature clouds (layer 2): the 11 category numbers.

Every number is 0 when a prediction is compared with itself. Categories 2 to
9 only mean something while the fold is preserved (TM-score, kept besides).
"""
from __future__ import annotations

import numpy as np

from . import contacts
from .similarity import lddt, tm_score

NAMES = ('global', 'secondary', 'boundaries', 'register', 'displacement', 'loops',
         'termini', 'core_packing', 'surface_contacts', 'confidence', 'ensemble')


def match_elements(element, reference) -> list:
    """(index in ``element``, index in ``reference``) of helices and strands that overlap.

    Same type, and at least half of the shorter one in common. Each reference
    element takes the candidate it overlaps most.
    """
    matches = []
    for b, (kind, start, end) in enumerate(zip(reference['type'], reference['start'], reference['end'])):
        if kind == 'L':
            continue
        overlap = np.minimum(element['end'], end) - np.maximum(element['start'], start)
        shorter = np.minimum(element['end'] - element['start'], end - start)
        allowed = (element['type'] == kind) & (2 * overlap >= shorter) & (overlap > 0)
        if allowed.any():
            matches.append((int(np.argmax(np.where(allowed, overlap, -1))), b))
    return matches


def compare(cloud, reference) -> dict:
    """The category numbers of ``cloud`` against ``reference``, with ``tm`` and per-residue masks."""
    residue, ref = cloud['residue'], reference['residue']
    ca, ref_ca = (c['matrix']['ca'].astype(float) for c in (cloud, reference))
    length = len(ref_ca)
    element_of = ref['element']
    kinds = reference['element']['type']
    structured = kinds[element_of] != 'L'
    same_element = element_of[:, None] == element_of[None, :]
    both_structured = structured[:, None] & structured[None, :]
    per_residue = lddt(ca, ref_ca, per_residue=True)

    def mean_or_zero(values):
        return float(np.nanmean(values)) if len(values) and not np.isnan(values).all() else 0.0

    # 3: ends of matched helices and strands.
    matches = match_elements(cloud['element'], reference['element'])
    shifts = [abs(int(cloud['element'][edge][a]) - int(reference['element'][edge][b]))
              for a, b in matches for edge in ('start', 'end')]

    # 4: residues that are in a ladder in both, but with other partners.
    in_ladder = (residue['partner'] >= 0).any(axis=1) & (ref['partner'] >= 0).any(axis=1)
    shifted = [not (set(residue['partner'][i]) & set(ref['partner'][i]) - {-1})
               for i in np.flatnonzero(in_ladder)]

    # 5: rigid elements that moved against each other.
    within = lddt(ca, ref_ca, pairs=same_element & both_structured)
    across = lddt(ca, ref_ca, pairs=~same_element & both_structured)

    # 6 and 7: loops inside the chain, and the ends before the first and after the last element.
    last = len(kinds) - 1
    terminus = ((element_of == 0) & (kinds[0] == 'L')) | ((element_of == last) & (kinds[last] == 'L'))
    loop = ~structured & ~terminus

    # 8 and 9: contacts among the reference's core and surface residues.
    core = ref['core']
    core_pairs = np.triu(core[:, None] & core[None, :])
    surface_pairs = np.triu(~core[:, None] & ~core[None, :])
    tight, ref_tight = (contacts.contact_map(x, contacts.TIGHT_CUTOFF, contacts.TIGHT_SEPARATION) & core_pairs
                        for x in (ca, ref_ca))
    surface, ref_surface = (contacts.contact_map(x) & surface_pairs for x in (ca, ref_ca))
    union = (surface | ref_surface).sum()

    def difference(table, name):
        if name not in table(cloud) or name not in table(reference):
            return float('nan')
        return float(np.mean(table(cloud)[name]) - np.mean(table(reference)[name]))

    return dict(
        tm=tm_score(ca, ref_ca),
        **{'global': 1.0 - lddt(ca, ref_ca)},
        secondary=float((residue['reduced'] != ref['reduced']).mean()),
        boundaries=float(np.mean(shifts)) if shifts else 0.0,
        register=float(np.mean(shifted)) if shifted else 0.0,
        displacement=0.0 if np.isnan(within) or np.isnan(across) else within - across,
        loops=1.0 - mean_or_zero(per_residue[loop]) if loop.any() else 0.0,
        termini=1.0 - mean_or_zero(per_residue[terminus]) if terminus.any() else 0.0,
        core_packing=float((tight.sum() - ref_tight.sum()) / max(ref_tight.sum(), 1)),
        surface_contacts=float((surface ^ ref_surface).sum() / union) if union else 0.0,
        confidence=difference(lambda c: c['residue'], 'plddt'),
        ensemble=difference(lambda c: c['residue'], 'flexibility'),
        masks=dict(lddt=per_residue, state_changed=residue['reduced'] != ref['reduced'],
                   loop=loop, terminus=terminus),
    )


def elements(cloud, reference) -> list:
    """Per helix and strand of ``reference``, where it is in ``cloud``.

    ``[type, start, end, start in cloud, end in cloud, lDDT of its residues]``;
    the positions in the cloud are None when none of its elements matches.
    """
    found = {b: a for a, b in match_elements(cloud['element'], reference['element'])}
    per_residue = lddt(cloud['matrix']['ca'].astype(float), reference['matrix']['ca'].astype(float), per_residue=True)
    table, rows = reference['element'], []
    for b, (kind, start, end) in enumerate(zip(table['type'], table['start'], table['end'])):
        if kind != 'L':
            a = found.get(b)
            rows.append([str(kind), int(start), int(end)]
                        + ([None, None] if a is None else [int(cloud['element'][edge][a]) for edge in ('start', 'end')])
                        + [round(float(np.nanmean(per_residue[start:end])), 4)])
    return rows


def categories(cloud, references) -> dict:
    """The category numbers and ``tm`` of a cloud against several references, averaged."""
    rows = [compare(cloud, reference) for reference in references]
    return {name: float(np.mean([row[name] for row in rows])) for name in ('tm',) + NAMES}
