"""Signal 2: how conserved each column is (the entropy of its letters).

The entropy of a column is the Shannon entropy, in bits, of its amino acids
in the non-query rows, every row counted once. AF3's own profile feature
counts every row once as well. Gaps and other letters are left out.

A column is moved to a wanted entropy by mixing its profile with one of two
ends: only its most frequent letter (entropy 0), or all 20 amino acids at
equal shares (entropy log2 20). Only as many cells are rewritten as the
counts need: a letter that has too many cells gives random ones of them to
the letters that have too few.

Removing the signal puts every column at the mean entropy of the columns.
It keeps exactly: the query row, the gaps, the deletion counts, letters
other than the 20 amino acids, and in every column the order of the letters
by frequency (the most frequent letter stays the most frequent). Collateral:
the rewritten cells lose their couplings and their row's ancestry, the
agreement with the query moves, and a column that becomes more variable gets
letters it never held, so signal 3 moves as well.

Putting it back starts from the real residues, which the state holds, and
not from the baseline: a column that gets its entropy back is the real
column, changed only as far as the parameters differ from their real value.
The other columns stay as in the baseline. All parameters at their real
value give the real MSA.
"""
from __future__ import annotations

import numpy as np

from ..a3m import Msa
from .edits import INDEX, LETTERS, choose, stretch

MAXIMUM = np.log2(20)
PARAMETERS = {
    # Entropy of every column outside the core (of every column when the context has no core).
    # 0: one letter per column; below 1 a multiplier on the entropy; 1: real;
    # above 1 the rest of the way to 2: all 20 amino acids equally frequent.
    'entropy_scale': dict(lower=0.0, upper=2.0, real=1.0),
    # The same for the columns buried in the reference prediction.
    'core_scale': dict(lower=0.0, upper=2.0, real=1.0),
    # Differences between the columns, applied before the scales. 0: every column at the
    # mean entropy; 1: real; 2: columns below the mean at 0, the others at the maximum.
    'contrast': dict(lower=0.0, upper=2.0, real=1.0),
    # Share of the columns that get their entropy back; the others stay at the mean entropy.
    'column_fraction': dict(lower=0.0, upper=1.0, real=1.0),
}


def _counts(residues: np.ndarray) -> np.ndarray:
    """(columns, 20) how often each amino acid is in each column."""
    columns = residues.shape[1]
    cells = INDEX[residues] + 1 + 21 * np.arange(columns)
    return np.bincount(cells.ravel(), minlength=21 * columns).reshape(columns, 21)[:, 1:]


def _entropy(counts: np.ndarray) -> np.ndarray:
    """Entropy in bits of every row of counts; 0 for a row without counts."""
    share = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1)
    return -(share * np.log2(np.where(share > 0, share, 1))).sum(axis=1) + 0.0


def _mean(entropy: np.ndarray, counts: np.ndarray) -> float:
    """Mean entropy of the columns that hold residues."""
    filled = counts.sum(axis=1) > 0
    return float(entropy[filled].mean()) if filled.any() else 0.0


def _whole(mixed: np.ndarray, total: np.ndarray) -> np.ndarray:
    """Whole numbers with the row sums ``total``: round down, then give the rest to the largest remainders."""
    result = np.floor(mixed + 1e-9)
    rank = np.argsort(np.argsort(result - mixed, axis=1, kind='stable'), axis=1)
    return (result + (rank < np.round(total - result.sum(axis=1))[:, None])).astype(int)


def _target_counts(counts: np.ndarray, wanted: np.ndarray) -> np.ndarray:
    """Counts per column that have the wanted entropy and the column's number of residues."""
    total = counts.sum(axis=1)
    entropy = _entropy(counts)
    sharpen = wanted < entropy
    peak = np.zeros(counts.shape)
    peak[np.arange(len(counts)), counts.argmax(axis=1)] = total
    end = np.where(sharpen[:, None], peak, total[:, None] / 20)
    # The entropy moves in one direction along the way to the end: bisect the share of the end.
    low, high = np.zeros(len(counts)), np.ones(len(counts))
    for _ in range(40):
        middle = (low + high) / 2
        reached = _entropy(_whole(counts + middle[:, None] * (end - counts), total))
        too_far = np.where(sharpen, reached < wanted, reached > wanted)
        low, high = np.where(too_far, low, middle), np.where(too_far, middle, high)
    # Whole counts do not reach every entropy: of the two sides take the nearer one.
    below, above = (_whole(counts + share[:, None] * (end - counts), total) for share in (low, high))
    nearer = np.abs(_entropy(below) - wanted) <= np.abs(_entropy(above) - wanted)
    result = np.where(nearer[:, None], below, above)
    return np.where((np.abs(wanted - entropy) < 1e-9)[:, None], counts, result)


def _redraw(residues: np.ndarray, wanted: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Non-query rows with every column at its wanted entropy, with as few cells changed as possible."""
    counts = _counts(residues)
    targets = _target_counts(counts, np.clip(wanted, 0.0, MAXIMUM))
    result = residues.copy()
    for column in np.flatnonzero((targets != counts).any(axis=1)):
        index = INDEX[residues[:, column]]
        surplus = counts[column] - targets[column]
        # The cells of each letter in random order; the first ``surplus`` of them are given away.
        cells = rng.permutation(np.flatnonzero(index >= 0))
        cells = cells[np.argsort(index[cells], kind='stable')]
        rank = np.arange(len(cells)) - np.repeat(np.cumsum(counts[column]) - counts[column], counts[column])
        freed = cells[rank < np.repeat(surplus, counts[column])]
        result[freed, column] = LETTERS[rng.permutation(np.repeat(np.arange(20), np.maximum(-surplus, 0)))]
    return result


def recover(msa: Msa, context=None) -> dict:
    """Mean column entropy in bits, its spread between the columns, and the agreement with the query."""
    residues = msa.residues[1:]
    counts = _counts(residues)
    filled = counts.sum(axis=1) > 0
    entropy = _entropy(counts)

    def mean(columns):
        return float(entropy[columns & filled].mean()) if (columns & filled).any() else 0.0

    result = dict(
        entropy=mean(filled),
        entropy_spread=float(entropy[filled].std()) if filled.any() else 0.0,   # between the columns
        # Share of the residues that are the query's letter: what a change of the entropy moves along.
        query_identity=float((residues == msa.residues[0]).sum() / max(counts.sum(), 1)),
    )
    if context is not None and 'core' in context:
        core = np.asarray(context['core'], dtype=bool)
        result['entropy_core'] = mean(core)
        result['entropy_surface'] = mean(~core)
    return result


def remove(msa: Msa, context, rng):
    counts = _counts(msa.residues[1:])
    mean = _mean(_entropy(counts), counts)
    residues = msa.residues.copy()
    residues[1:] = _redraw(msa.residues[1:], np.full(msa.columns, mean), rng)
    return Msa(residues, msa.deletions.copy()), dict(residues=msa.residues.copy())


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    real = state['residues']
    if real.shape != baseline.residues.shape:
        raise ValueError('The baseline does not have the rows and columns of the removed signal')
    counts = _counts(real[1:])
    entropy = _entropy(counts)
    mean = _mean(entropy, counts)
    wanted = stretch(parameters['contrast'], mean, entropy, np.where(entropy < mean, 0.0, MAXIMUM))
    scale = np.full(baseline.columns, float(parameters['entropy_scale']))
    if context is not None and 'core' in context:
        scale[np.asarray(context['core'], dtype=bool)] = parameters['core_scale']
    wanted = stretch(scale, 0.0, wanted, MAXIMUM)
    restored = choose(baseline.columns, parameters['column_fraction'], rng)
    residues = baseline.residues.copy()
    residues[1:, restored] = _redraw(real[1:, restored], wanted[restored], rng)
    return Msa(residues, baseline.deletions.copy())
