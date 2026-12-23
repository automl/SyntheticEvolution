"""Contacts, burial and strand pairing of one model."""
from __future__ import annotations

import numpy as np

from hpo.pipeline.extraction import PROTEIN_DEFAULTS

from .secondary import MAX_ACCESSIBILITY
from .similarity import distances

CUTOFF = PROTEIN_DEFAULTS['cutoff']             # 8 A between C-alpha atoms
MIN_SEPARATION = PROTEIN_DEFAULTS['min_separation']
TIGHT_CUTOFF = 6.0
TIGHT_SEPARATION = 3
# Sequence separation classes of a contact: short, medium, long.
RANGES = dict(short=(6, 12), medium=(12, 24), long=(24, None))
NEIGHBOR_RADIUS = 10.0                          # C-beta neighbors
CORE_ACCESSIBILITY = 0.2                        # relative accessibility below this is core


def separation(length: int) -> np.ndarray:
    index = np.arange(length)
    return np.abs(index[:, None] - index[None, :])


def contact_map(ca, cutoff=CUTOFF, min_separation=MIN_SEPARATION) -> np.ndarray:
    """Symmetric boolean map; the pairs with i < j are ``hpo``'s ``contact_pairs``."""
    return (distances(ca) <= cutoff) & (separation(len(ca)) >= min_separation)


def residue_counts(ca) -> dict:
    """Contacts per residue: by sequence separation at 8 A, and tight ones at 6 A."""
    contacts, apart = contact_map(ca), separation(len(ca))
    counts = {}
    for name, (low, high) in RANGES.items():
        chosen = (apart >= low) if high is None else (apart >= low) & (apart < high)
        counts[f'contacts_{name}'] = (contacts & chosen).sum(axis=1)
    counts['contacts_tight'] = contact_map(ca, TIGHT_CUTOFF, TIGHT_SEPARATION).sum(axis=1)
    return counts


def burial(model, accessibility) -> dict:
    """C-beta neighbor count, relative accessibility, and the core flag per residue."""
    maximum = np.array([MAX_ACCESSIBILITY[letter] for letter in model.sequence], dtype=float)
    relative = accessibility / maximum
    return dict(
        neighbors=(distances(model.cb) <= NEIGHBOR_RADIUS).sum(axis=1) - 1,
        accessibility=relative,
        core=relative < CORE_ACCESSIBILITY,
    )


def strand_pairs(element_of, element_type, partner, parallel) -> dict:
    """Per element its (up to two) partner strands, from DSSP's bridge partners.

    ``register`` is the value that stays constant along a ladder: i + j for an
    antiparallel pair, j - i for a parallel one (the median over its bridges).
    Elements without a partner hold -1 and NaN.
    """
    count = len(element_type)
    ladders = {}
    for index in range(len(element_of)):
        for other, is_parallel in zip(partner[index], parallel[index]):
            if other < 0:
                continue
            a, b = element_of[index], element_of[other]
            if a == b or element_type[a] != 'E' or element_type[b] != 'E':
                continue
            ladders.setdefault((a, b), []).append(
                (bool(is_parallel), other - index if is_parallel else other + index))
    result = dict(
        partner=np.full((count, 2), -1),
        parallel=np.zeros((count, 2), dtype=bool),
        register=np.full((count, 2), np.nan),
    )
    filled = np.zeros(count, dtype=int)
    # The partners with the most bridges come first.
    for (a, b), bridges in sorted(ladders.items(), key=lambda item: -len(item[1])):
        if filled[a] == 2:
            continue
        slot = filled[a]
        result['partner'][a, slot] = b
        result['parallel'][a, slot] = np.mean([bridge[0] for bridge in bridges]) > 0.5
        result['register'][a, slot] = np.median([bridge[1] for bridge in bridges])
        filled[a] += 1
    return result
