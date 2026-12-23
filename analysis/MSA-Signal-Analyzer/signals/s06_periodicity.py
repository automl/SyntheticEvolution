"""Signal 6: hydrophobic periodicity of the substitutions in helices and strands.

The profile of a column is the hydrophobicity that its substitutions add:
the Eisenberg value of every residue that is not the query's, summed over the
non-query rows and divided by their number. Inside a helix or strand of the
reference prediction (``context['reduced']``, at least 4 residues) the
profile holds a wave of the element's period, 3.6 or 2 residues. The query's
own periodicity is not part of the signal and is always present.

Removing the signal renames amino acids per column, the same in every row,
until the profile no longer holds that wave. Putting it back renames toward
the profile with the wave at the chosen amplitude, period and phase. A
renaming is at most three exchanges of two letters, each the one that comes
closest to the wanted profile, so few letters lose their meaning. What is
left of the wave is what these exchanges cannot reach.

The query's letter, Gly and Pro are never renamed. Gaps, deletions, the
entropy of every column, the mutual information between columns, the
identity between any two rows (query included) and all Gly and Pro stay
exactly as they are. Collateral: the class and identity of the renamed
letters in the columns of helices and strands, which is the class tolerance.
"""
from __future__ import annotations

import numpy as np

from ..a3m import AMINO_ACIDS, Msa
from ..features.geometry import HYDROPHOBICITY, PERIOD
from .edits import INDEX, LETTERS, choose, relabel

PARAMETERS = {
    # Multiplier on the wave of every element; above 1 until the letters of the columns allow no more.
    'amplitude': dict(lower=0.0, upper=3.0, real=1.0),
    # Period of the wave that is written into helices and into strands, in residues.
    'helix_period': dict(lower=2.0, upper=5.0, real=PERIOD['H']),
    'strand_period': dict(lower=2.0, upper=5.0, real=PERIOD['E']),
    # Shift of the wave against the real one, as a share of the written period.
    'phase': dict(lower=0.0, upper=1.0, real=0.0),
    # Share of the elements that carry a wave; the others stay flat.
    'element_fraction': dict(lower=0.0, upper=1.0, real=1.0),
}
SCALE = np.array([HYDROPHOBICITY[letter] for letter in AMINO_ACIDS])
FIXED = [AMINO_ACIDS.index(letter) for letter in 'GP']
MIN_LENGTH = 4                          # residues of an element
PERIODS = np.arange(2.0, 5.05, 0.1)     # where recover looks for the strongest period
EXCHANGES = 3                           # at most, per column


def _substitutions(msa: Msa):
    """(columns, 20) share of the non-query rows per amino acid, 0 for the query's, and which letters may be renamed."""
    query = INDEX[msa.residues[0]]
    if (query < 0).any():
        raise ValueError('The query holds letters other than the 20 amino acids')
    counts = np.stack([(msa.residues[1:] == letter).sum(axis=0) for letter in LETTERS], axis=1) / max(msa.rows - 1, 1)
    free = np.ones(counts.shape, dtype=bool)
    free[:, FIXED] = False
    free[np.arange(msa.columns), query] = False
    counts[np.arange(msa.columns), query] = 0
    return counts, free


def _elements(reduced) -> list:
    """(kind, start, end) of every helix (H) and strand (E) of at least MIN_LENGTH residues."""
    edges = np.flatnonzero(np.concatenate([[True], reduced[1:] != reduced[:-1], [True]]))
    return [(str(reduced[start]), start, end) for start, end in zip(edges[:-1], edges[1:])
            if reduced[start] in PERIOD and end - start >= MIN_LENGTH]


def _moment(values, period: float) -> complex:
    """Hydrophobic moment of an element at a period: its length says how strong the wave is, its angle where."""
    return ((values - values.mean()) * np.exp(-2j * np.pi * np.arange(len(values)) / period)).sum() / len(values)


def recover(msa: Msa, context) -> dict:
    """Per element type the moment at its period, the part of it in phase with the query's own
    hydrophobic wave, and the period between 2 and 5 at which the moment is largest."""
    profile = (_substitutions(msa)[0] * SCALE).sum(axis=1)
    own = SCALE[INDEX[msa.residues[0]]]
    result = {}
    for kind, name in (('H', 'helix'), ('E', 'strand')):
        spans = [(start, end) for element, start, end in _elements(context['reduced']) if element == kind]
        moments = np.array([_moment(profile[start:end], PERIOD[kind]) for start, end in spans])
        query = np.array([_moment(own[start:end], PERIOD[kind]) for start, end in spans])
        aligned = (moments * query.conj()).real / np.maximum(np.abs(query), 1e-9)
        spectrum = np.array([sum(abs(_moment(profile[start:end], period)) for start, end in spans)
                             for period in PERIODS])
        result[f'{name}_moment'] = float(np.abs(moments).mean()) if spans else 0.0
        result[f'{name}_aligned'] = float(aligned.mean()) if spans else 0.0
        result[f'{name}_period'] = float(PERIODS[spectrum.argmax()]) if spectrum.any() else 0.0
    return result


def _waves(length: int, period: float, shift: float = 0.0) -> np.ndarray:
    angle = 2 * np.pi * (np.arange(length) - shift) / period
    return np.stack([np.cos(angle), np.sin(angle)], axis=1)


def _target(profile, elements, amplitudes, periods: dict, phase: float) -> np.ndarray:
    """The profile with the wave of every element replaced by the one the parameters ask for."""
    target = profile.copy()
    for (kind, start, end), amplitude in zip(elements, amplitudes):
        real = _waves(end - start, PERIOD[kind])
        # Least squares fit of a constant and the wave; rcond drops the sine of period 2, which is zero.
        basis = np.column_stack([np.ones(end - start), real])
        weights = np.linalg.lstsq(basis, profile[start:end], rcond=1e-9)[0][1:]
        written = _waves(end - start, periods[kind], phase * periods[kind])
        target[start:end] += amplitude * (written @ weights) - real @ weights
    return target


def _rename(counts, free, target) -> np.ndarray:
    """Per column a renaming of the free letters that brings the profile close to the target."""
    columns = np.arange(len(counts))
    tables = np.tile(np.arange(20), (len(counts), 1))
    for _ in range(EXCHANGES):
        scale = SCALE[tables]
        error = (counts * scale).sum(axis=1) - target
        # Exchanging the new names of letters a and b changes the profile by (count a - count b) * (scale b - scale a).
        change = (counts[:, :, None] - counts[:, None, :]) * (scale[:, None, :] - scale[:, :, None])
        change[~(free[:, :, None] & free[:, None, :])] = 0
        after = np.abs(error[:, None, None] + change).reshape(len(counts), -1)
        best = after.argmin(axis=1)
        better = np.flatnonzero(after[columns, best] < np.abs(error) - 1e-9)
        if not len(better):
            break
        first, second = np.divmod(best[better], 20)
        tables[better, first], tables[better, second] = tables[better, second], tables[better, first]
    return tables


def remove(msa: Msa, context, rng):
    counts, free = _substitutions(msa)
    elements = _elements(context['reduced'])
    target = _target((counts * SCALE).sum(axis=1), elements, np.zeros(len(elements)), PERIOD, 0.0)
    tables = _rename(counts, free, target)
    return Msa(relabel(msa.residues, tables), msa.deletions.copy()), dict(permutation=tables)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    removal = state['permutation']
    if len(removal) != baseline.columns:
        raise ValueError('The baseline does not have the columns of the removed signal')
    counts, free = _substitutions(baseline)
    # The counts of the real MSA: its letter i is called removal[i] in the baseline.
    counts = np.take_along_axis(counts, removal, axis=1)
    elements = _elements(context['reduced'])
    amplitudes = parameters['amplitude'] * choose(len(elements), parameters['element_fraction'], rng)
    periods = dict(H=parameters['helix_period'], E=parameters['strand_period'])
    target = _target((counts * SCALE).sum(axis=1), elements, amplitudes, periods, parameters['phase'])
    # What a real letter becomes, written for the names the letters have in the baseline.
    tables = np.empty_like(removal)
    np.put_along_axis(tables, removal, _rename(counts, free, target), axis=1)
    return Msa(relabel(baseline.residues, tables), baseline.deletions.copy())
