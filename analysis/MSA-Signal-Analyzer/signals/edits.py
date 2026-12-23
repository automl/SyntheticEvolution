"""Edits shared by several signals."""
from __future__ import annotations

import numpy as np

from ..a3m import AMINO_ACIDS

LETTERS = np.frombuffer(AMINO_ACIDS.encode(), dtype=np.uint8)
# ASCII code -> position in AMINO_ACIDS, -1 for gaps and other letters.
INDEX = np.full(256, -1)
INDEX[LETTERS] = np.arange(20)


def relabel(residues: np.ndarray, tables: np.ndarray) -> np.ndarray:
    """Rename the amino acids of every column by that column's permutation.

    ``tables[c, i]`` is the amino acid (position in AMINO_ACIDS) that amino
    acid ``i`` becomes in column ``c``. Row 0, gaps and other letters stay.
    A permutation keeps a column's entropy, its gaps and its mutual
    information with every other column.
    """
    result = residues.copy()
    index = INDEX[residues[1:]]
    renamed = LETTERS[np.take_along_axis(tables.T, np.maximum(index, 0), axis=0)]
    result[1:] = np.where(index >= 0, renamed, residues[1:])
    return result


def stochastic_round(values: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Round up with the probability of the fractional part, so the mean is kept."""
    values = np.round(values, 9)    # 2.9999999999 is 3, not 2 with a chance of 3
    floor = np.floor(values)
    return floor + (rng.random(values.shape) < values - floor)


def stretch(value, low, real, high):
    """``low`` at 0, ``real`` at 1, ``high`` at 2, straight lines in between."""
    return np.where(value <= 1, low + value * (real - low), real + (value - 1) * (high - real))


def choose(count: int, share: float, rng: np.random.Generator, bias_to=None, bias: float = 0.5) -> np.ndarray:
    """Boolean mask over ``count`` items with ``share`` of them chosen at random.

    With ``bias_to`` (a boolean mask) the share applies to both groups at
    ``bias`` 0.5, only to the items in ``bias_to`` at 1, only to the others at 0.
    """
    chosen = np.zeros(count, dtype=bool)
    groups = [(np.arange(count), 1.0)] if bias_to is None else [
        (np.flatnonzero(bias_to), min(1.0, 2 * bias)), (np.flatnonzero(~bias_to), min(1.0, 2 * (1 - bias)))]
    for members, factor in groups:
        picked = int(round(share * factor * len(members)))
        chosen[rng.choice(members, size=picked, replace=False)] = True
    return chosen


def shuffle_columns(msa, rng: np.random.Generator):
    """Permute every column across the non-query rows (a residue moves with its deletion count).

    Column profiles and gap fractions stay exact; everything between columns
    and between rows is lost. The coarse reference of the first plan.
    """
    result = msa.copy()
    for column in range(msa.columns):
        order = rng.permutation(msa.rows - 1) + 1
        result.residues[1:, column] = msa.residues[order, column]
        result.deletions[1:, column] = msa.deletions[order, column]
    return result
