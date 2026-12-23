"""What the coupling signals (1, 7 and 10) share: the coupling map and the mosaic of rows.

The coupling of two columns is their mutual information over the rows in
which both hold a residue, times the share of such rows, with the average
product correction. ``recover`` computes it on a fixed subset of rows, so it
costs the same on every MSA; ``remove`` runs once and uses all rows.

Signals 1 and 10 rebuild an MSA as a mosaic: every cell stays in its column
(a residue moves with its deletion count), so all column profiles stay
exact, but it may come from another row. Two columns are coupled in the rows
in which both take their cell from the same real row. ``mosaic`` decides
which columns do, ``sources`` deals the rows.
"""
from __future__ import annotations

import numpy as np

from ..a3m import Msa
from .edits import INDEX

ROWS = 1000     # rows from which recover computes a coupling map
LONG = 12       # sequence separation from which a pair is long-range
PATTERNS = 16   # mosaics an MSA is built from, each on its own share of the rows


def sample(msa: Msa, count: int = ROWS) -> np.ndarray:
    """At most ``count`` non-query rows, evenly spaced: the same rows for the same MSA."""
    if msa.rows - 1 <= count:
        return np.arange(1, msa.rows)
    return np.linspace(1, msa.rows - 1, count).round().astype(int)


def coupling_map(residues: np.ndarray) -> np.ndarray:
    """(columns, columns) corrected mutual information of the rows given, in nats. Diagonal 0."""
    rows, columns = residues.shape
    if rows < 2 or columns < 3:
        return np.zeros((columns, columns))
    index = INDEX[residues]
    row, column = np.nonzero(index >= 0)
    onehot = np.zeros((rows, columns * 20), dtype=np.float32)
    onehot[row, column * 20 + index[row, column]] = 1
    present = (index >= 0).astype(np.float32)

    def entropy(counts):
        # count * log(count); a count of 0 or 1 adds nothing.
        counts *= np.log(np.maximum(counts, 1))
        return counts

    # Rows with amino acid a in column i and b in column j; with a in i and any residue in j; with both.
    joint = np.einsum('iajb->ij', entropy(onehot.T @ onehot).reshape(columns, 20, columns, 20))
    one = entropy(onehot.T @ present).reshape(columns, 20, columns).sum(axis=1)
    both = entropy(present.T @ present)
    information = (joint - one - one.T + both).astype(float) / rows
    np.fill_diagonal(information, 0)
    mean = information.sum(axis=0) / (columns - 1)
    if mean.mean() > 0:
        information -= np.outer(mean, mean) / mean.mean()
    np.fill_diagonal(information, 0)
    return information


def strongest_pairs(coupling: np.ndarray, count: int, separation: int = 1) -> np.ndarray:
    """(count, 2) the most coupled pairs i < j at least ``separation`` apart, strongest first."""
    i, j = np.triu_indices(len(coupling), k=separation)
    order = np.argsort(-coupling[i, j], kind='stable')[:count]
    return np.stack([i[order], j[order]], axis=1)


def mosaic(columns: int, together: np.ndarray, apart: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Per column a colour: columns of one colour take their cells from the same real row.

    The two columns of a pair in ``apart`` never share a colour. Those of a
    pair in ``together`` do, unless that would bring a pair of ``apart``
    together; the pairs are tried in random order, so every call gives up
    other pairs. Colour 0 is the largest group. Without ``apart`` all is 0.
    """
    blocked = np.zeros((columns, columns), dtype=bool)
    blocked[apart[:, 0], apart[:, 1]] = blocked[apart[:, 1], apart[:, 0]] = True
    group = np.arange(columns)
    for i, j in together[rng.permutation(len(together))]:
        first, second = group == group[i], group == group[j]
        if not blocked[np.ix_(first, second)].any():
            group[second] = group[i]
    colour = np.full(columns, -1)
    sizes = np.bincount(group, minlength=columns)
    for name in np.argsort(-sizes, kind='stable')[:np.count_nonzero(sizes)]:
        members = group == name
        taken = colour[blocked[members].any(axis=0)]
        colour[members] = next(free for free in range(columns) if free not in taken)
    return colour


def sources(rows: int, columns: int, together: np.ndarray, apart: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """(rows, columns) the row every cell is taken from: in every column a permutation of the rows.

    The rows are dealt in turn to up to PATTERNS mosaics, so a pair that one
    mosaic gives up is together in the rows of others. Colour 0 keeps its
    own row, every other colour takes another row of the same mosaic.
    """
    source = np.repeat(np.arange(rows)[:, None], columns, axis=1)
    patterns = max(1, min(PATTERNS, rows // 16))
    for pattern in range(patterns):
        colour = mosaic(columns, together, apart, rng)
        block = np.arange(pattern, rows, patterns)
        for name in range(1, colour.max() + 1):
            source[np.ix_(block, np.flatnonzero(colour == name))] = rng.permutation(block)[:, None]
    return source
