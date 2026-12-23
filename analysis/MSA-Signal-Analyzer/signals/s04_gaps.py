"""Signal 4: how many gaps the rows have and where they are.

The gaps of a row form runs. A run that touches an end of the row is
terminal (the row covers only a part of the query), the others are internal.

Removing the signal fills every gap of the non-query rows with a letter
drawn from the residues of its column (the query's letter where a column
holds no residue). It keeps exactly: the query row, every residue of the
real MSA and all deletion counts. Collateral: the filled cells follow the
column profile only, so they carry no coupling, and rows that were fragments
become full rows, which moves the effective depth.

Putting it back draws runs from the real runs until the wanted number of
gap cells is reached. The first time a run is drawn it lies in its row, at
its place. When all runs are used up they are drawn again, as copies in
other rows on the same columns. The parameters set how many cells are
wanted, how they are split between terminal and internal runs, how long the
runs are, how unequal the rows are and whether an internal run stays on its
columns. All parameters at their real value give the real MSA.

What the result keeps exactly: the query row; a cell is a gap or holds the
letter of the baseline, which is the real letter where the real MSA has one;
a residue under a new gap is lost together with its deletion count (no real
gap carries one), all other deletion counts stay. Runs may land on each
other, so the result can hold fewer gaps than were asked for, most of all at
a large gap scale and in columns that are mostly gaps; ``recover`` shows
what was reached. A row may lose all its residues, and AF3 drops rows that
repeat an earlier row.
"""
from __future__ import annotations

import numpy as np

from ..a3m import GAP, Msa
from .edits import choose, stochastic_round, stretch

PARAMETERS = {
    # Multiplier on the number of gap cells. Below 1 a part of the runs is left out. Above 1
    # runs are copied into other rows on their columns: a column with the gap fraction g
    # ends near 1 - (1 - g) ** scale: at 4 a column with 40 % gaps holds 87 % gaps.
    'gap_scale': dict(lower=0.0, upper=4.0, real=1.0),
    # Multiplier on the length of every run, at the same number of gap cells. Below 1 a run
    # is cut into pieces and all but the first go to other rows (0: single gaps).
    # Above 1 fewer runs are drawn and each is longer (4: a quarter of the runs, four times as long).
    'run_length': dict(lower=0.0, upper=4.0, real=1.0),
    # Share of the gap cells that are in terminal runs: 0 none, 0.5 the real share, 1 all.
    'end_bias': dict(lower=0.0, upper=1.0, real=0.5),
    # Differences between the rows that have gaps, in their number of gaps, made by
    # stretching the runs of a row. 0: all these rows have the mean number; 1: real;
    # 2: rows below the mean have no gaps and rows above it nothing but gaps.
    'row_concentration': dict(lower=0.0, upper=2.0, real=1.0),
    # Share of the internal runs that stay on their columns; the others go to random columns.
    'loop_alignment': dict(lower=0.0, upper=1.0, real=1.0),
}


def _runs(gaps: np.ndarray):
    """The runs of True in every row: row, first column and length of each."""
    edge = np.zeros((gaps.shape[0], 1), dtype=bool)
    padded = np.hstack([edge, gaps, edge])
    row, start = np.nonzero(padded[:, 1:-1] & ~padded[:, :-2])
    end = np.nonzero(padded[:, 1:-1] & ~padded[:, 2:])[1]
    return row, start, end - start + 1


def _paint(row, start, length, rows: int, columns: int) -> np.ndarray:
    """(rows, columns) mask that is True inside the given runs."""
    width = columns + 1
    edges = (np.bincount(row * width + start, minlength=rows * width)
             - np.bincount(row * width + start + length, minlength=rows * width))
    return np.cumsum(edges.reshape(rows, width), axis=1)[:, :columns] > 0


def _variation(counts: np.ndarray) -> float:
    """Standard deviation over mean: 0 when all counts are equal."""
    return float(counts.std() / counts.mean()) if counts.any() else 0.0


def _draw(members: np.ndarray, size: np.ndarray, wanted: float, rng: np.random.Generator):
    """Draw from ``members``, all of them in random order and then all again, until their
    lengths ``size`` add up to ``wanted``. Returns what was drawn and in which round."""
    if not len(members) or wanted <= 0:
        return np.zeros(0, dtype=int), np.zeros(0, dtype=int)
    rounds = int(np.ceil(wanted / size[members].sum()))
    taken = np.concatenate([rng.permutation(members) for _ in range(rounds)])
    kept = np.cumsum(size[taken]) - size[taken] < wanted
    return taken[kept], (np.arange(len(taken)) // len(members))[kept]


def recover(msa: Msa, context=None) -> dict:
    """Gap fraction, mean run length, share of the gaps in terminal runs, and how unequal
    the rows and the columns are in their gaps."""
    gaps = msa.residues[1:] == GAP
    _, start, length = _runs(gaps)
    terminal = (start == 0) | (start + length == msa.columns)
    # Per column the number of internal runs that cover it.
    edges = (np.bincount(start[~terminal], minlength=msa.columns + 1)
             - np.bincount((start + length)[~terminal], minlength=msa.columns + 1))
    internal = np.cumsum(edges)[:msa.columns]
    result = dict(
        gap_fraction=float(gaps.mean()) if gaps.size else 0.0,
        run_length=float(length.mean()) if len(length) else 0.0,
        terminal_share=float(length[terminal].sum() / length.sum()) if len(length) else 0.0,
        row_concentration=_variation(gaps.sum(axis=1)),     # of the gaps per row
        column_concentration=_variation(internal),          # of the internal gaps per column
    )
    if context is not None and 'reduced' in context:
        loops = np.asarray(context['reduced']) == 'C'
        result['internal_loop_share'] = float(internal[loops].sum() / internal.sum()) if internal.any() else 0.0
    return result


def remove(msa: Msa, context, rng):
    gaps = msa.residues == GAP
    gaps[0] = False
    residues = msa.residues.copy()
    for column in np.flatnonzero(gaps.any(axis=0)):
        letters = msa.residues[1:, column][~gaps[1:, column]]
        if not len(letters):
            letters = msa.residues[:1, column]
        residues[gaps[:, column], column] = rng.choice(letters, size=gaps[:, column].sum())
    return Msa(residues, msa.deletions.copy()), dict(gaps=gaps)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    if state['gaps'].shape != baseline.residues.shape:
        raise ValueError('The baseline does not have the rows and columns of the removed gaps')
    real = state['gaps'][1:]
    rows, columns = real.shape
    row, start, length = _runs(real)
    at_end = start + length == columns
    terminal = (start == 0) | at_end

    # Row concentration: every run gets longer or shorter by the factor of its row. A
    # terminal run keeps its end of the row, an internal run its middle.
    per_row = real.sum(axis=1)
    mean = per_row[per_row > 0].mean() if len(row) else 0.0
    row_wanted = stretch(parameters['row_concentration'], mean, per_row, np.where(per_row < mean, 0, columns))
    extent = np.minimum(length * (row_wanted / np.maximum(per_row, 1))[row], columns)
    extent = stochastic_round(extent, rng).astype(int)
    begin = np.where(at_end, columns - extent, np.where(start == 0, 0, start + (length - extent) // 2))
    begin = np.clip(begin, 0, columns - extent)

    # Run length: a run that gets shorter is cut into pieces of about the new length,
    # numbered from the end of the row for a terminal run. A run that gets longer is one piece.
    size = np.clip(parameters['run_length'] * extent, 1, columns)
    pieces = np.where(extent > 0, np.maximum(stochastic_round(extent / size, rng), 1), 0).astype(int)
    whole = np.maximum(stochastic_round(size, rng).astype(int), extent)
    run = np.repeat(np.arange(len(row)), pieces)
    number = np.arange(len(run)) - np.repeat(np.cumsum(pieces) - pieces, pieces)
    before = number * whole[run] // pieces[run]
    width = (number + 1) * whole[run] // pieces[run] - before

    # Gap scale and end bias: the gap cells wanted in terminal and in internal runs, and
    # the pieces that give them.
    cells = length.sum()
    in_terminal = float(stretch(2 * parameters['end_bias'], 0, length[terminal].sum(), cells))
    drawn = [_draw(np.flatnonzero(members[run]), width, parameters['gap_scale'] * wanted, rng)
             for members, wanted in ((terminal, in_terminal), (~terminal, cells - in_terminal))]
    taken, again = (np.concatenate(parts) for parts in zip(*drawn))
    if not len(taken):
        return baseline.copy()
    run, number, before, width = run[taken], number[taken], before[taken], width[taken]

    # Rows: the first piece of a run stays in the run's row the first time it is drawn.
    # All pieces with the same number and round move on by the same random number of rows,
    # so they do not land on each other.
    turn = number + again * pieces.max()
    shift = rng.integers(1, max(rows, 2), size=turn.max() + 1)
    shift[0] = 0
    target = (row[run] + shift[turn]) % rows

    # Columns: a piece lies inside its run; a longer run grows away from the end of the
    # row, an internal one to both sides.
    grown = np.where(terminal[run], 0, (extent - whole)[run] // 2)
    first = begin[run] + np.where(at_end[run], extent[run] - before - width, before + grown)
    # Loop alignment: the internal runs that do not stay on their columns.
    internal = np.flatnonzero(~terminal[run])
    loose = internal[~choose(len(internal), parameters['loop_alignment'], rng)]
    first[loose] = rng.integers(0, columns - width[loose] + 1)
    first = np.clip(first, 0, columns - width)

    gaps = _paint(target, first, width, rows, columns)
    residues, deletions = baseline.residues.copy(), baseline.deletions.copy()
    residues[1:][gaps] = GAP
    deletions[1:][gaps & ~real] = 0
    return Msa(residues, deletions)
