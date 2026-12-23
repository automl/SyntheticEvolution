"""Signal 11: subfamilies, and the columns that tell them apart.

The rows of an MSA fall into subfamilies, and some columns hold a different
residue in each of them (specificity-determining columns). To find both
without a circle the columns are split by a fixed rule: one half (the anchor
columns) is only used to cluster the rows and is never edited; the other
half (the candidate columns) is only tested against the clusters. A
candidate column is specificity-determining if it explains at least
``THRESHOLD`` of the entropy of the cluster label.

Removing the signal permutes, in every specificity-determining column, the
residues among the rows that hold one (a residue moves with its deletion
count). Column profiles, gaps and the anchor columns stay exactly as they
are, so the same clusters are found afterwards, and the shuffled columns no
longer know them. Putting it back sorts the residues back, as far as the
parameters say. With all parameters at their ``real`` value the result is
the real MSA.

The clusters come from a Ward tree of ``SAMPLE`` evenly spaced rows, cut
into ``CLUSTERS`` clusters; every other row is put into the cluster whose
profile it fits best.
"""
from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

from ..a3m import GAP, Msa
from .edits import INDEX, choose

CLUSTERS = 8        # the tree is cut into this many clusters, for every protein
SAMPLE = 1024       # rows the tree is built from
THRESHOLD = 0.05    # share of the cluster entropy a specificity-determining column explains
SHUFFLES = 4        # label shuffles that give the chance level of that share

PARAMETERS = {
    # Number of clusters kept apart: the tree is cut into this many (rounded). The
    # rows of clusters that fall together exchange their residues.
    'cluster_count': dict(lower=1.0, upper=float(CLUSTERS), real=float(CLUSTERS)),
    # Share of the specificity-determining columns that are sorted back, the
    # strongest first; the others stay shuffled.
    'column_fraction': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of the rows that get residues of their own cluster; the others
    # exchange theirs across all clusters.
    'cluster_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
    # Share of those rows that get exactly their own residues; the others
    # exchange theirs inside their cluster.
    'row_fidelity': dict(lower=0.0, upper=1.0, real=1.0),
}


def anchor_columns(columns: int) -> np.ndarray:
    """The half of the columns the rows are clustered on: fixed, random, the same for every MSA of that length."""
    anchor = np.zeros(columns, dtype=bool)
    anchor[np.random.default_rng(0).permutation(columns)[:(columns + 1) // 2]] = True
    return anchor


def _clusters(index: np.ndarray):
    """Cluster the rows on amino acid indices (rows, columns), -1 where there is none.

    Returns the cluster of every row, per number of clusters kept apart the
    group every cluster then belongs to, the sampled rows and of each of
    them the nearest other sampled row.
    """
    rows, columns = index.shape
    merges = np.zeros((CLUSTERS, CLUSTERS), dtype=int)
    sample = np.unique(np.linspace(0, rows - 1, min(rows, SAMPLE)).round().astype(int))
    if len(sample) < 2:
        return np.zeros(rows, dtype=int), merges, sample, sample
    letters = (index[sample][:, :, None] == np.arange(20)).astype(np.float32)
    flat = letters.reshape(len(sample), -1)
    held = (index[sample] >= 0).astype(np.float32)
    # Share of mismatches among the columns where both rows hold a residue.
    distance = 1 - (flat @ flat.T) / np.maximum(held @ held.T, 1)
    np.fill_diagonal(distance, np.inf)
    neighbor = sample[distance.argmin(axis=1)]
    if len(sample) < 2 * CLUSTERS:      # too few rows to speak of subfamilies: one cluster
        return np.zeros(rows, dtype=int), merges, sample, neighbor
    np.fill_diagonal(distance, 0)
    tree = linkage(squareform(np.sqrt(np.maximum(distance, 0)), checks=False), 'ward')
    # Follow the merges of the tree; keep its last cuts, into CLUSTERS clusters down to one.
    node = np.arange(len(sample))       # the node of the tree every sampled row is in
    cuts = np.zeros((CLUSTERS, len(sample)), dtype=int)
    for step, (first, second) in enumerate(tree[:, :2].astype(int)):
        if len(sample) - step <= CLUSTERS:
            cuts[len(sample) - step - 1] = np.unique(node, return_inverse=True)[1]
        node[(node == first) | (node == second)] = len(sample) + step
    fine = cuts[-1]
    merges[:, fine] = cuts
    # A row outside the sample goes to the cluster whose members it agrees with most: the
    # sum over its residues of their frequency in the cluster. Slot 20 of a column is for no residue.
    slot = np.arange(columns) * 21 + np.where(index < 0, 20, index)
    agreement = np.zeros((fine.max() + 1, rows))
    for cluster in range(fine.max() + 1):
        counts = letters[fine == cluster].sum(axis=0)
        profile = np.zeros((columns, 21))
        profile[:, :20] = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1)
        agreement[cluster] = profile.ravel().take(slot, mode='clip').sum(axis=1)
    labels = agreement.argmax(axis=0)
    labels[sample] = fine
    return labels, merges, sample, neighbor


def _entropy(counts: np.ndarray, total: np.ndarray) -> np.ndarray:
    share = counts / np.maximum(total, 1)[:, None]
    return -(share * np.log(np.where(share > 0, share, 1))).sum(axis=1)


def _explained(index: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Per column the share of the entropy of the cluster label that its residues explain.

    The mutual information of cluster and amino acid among the rows with
    one, less the mean of what the column shows with the labels shuffled
    over the rows (the chance level of a table of that size), over the
    entropy of the label. Around 0, also below, for a column that knows
    nothing of the clusters; 0 where the label does not vary.
    """
    columns = index.shape[1]
    slot = np.arange(columns) * CLUSTERS * 21 + np.where(index < 0, 20, index)     # slot 20: no residue

    def information(labels):
        table = np.bincount((slot + 21 * labels[:, None]).ravel(), minlength=columns * CLUSTERS * 21)
        table = table.reshape(columns, CLUSTERS, 21)[:, :, :20]
        total = table.sum(axis=(1, 2))
        label = _entropy(table.sum(axis=2), total)
        return label + _entropy(table.sum(axis=1), total) - _entropy(table.reshape(columns, CLUSTERS * 20), total), label

    found, label = information(labels)
    rng = np.random.default_rng(0)
    chance = np.mean([information(rng.permutation(labels))[0] for _ in range(SHUFFLES)], axis=0)
    return np.divide(found - chance, label, out=np.zeros(columns), where=label > 1e-12)


def _analyze(msa: Msa):
    """The candidate columns, the amino acid indices of the rows in them, and the clusters."""
    anchor = anchor_columns(msa.columns)
    index = INDEX[msa.residues[1:]]
    # take lays its result out row by row, a mask does not; the sums over rows are twice as fast on it.
    candidates = np.flatnonzero(~anchor)
    return (candidates, index.take(candidates, axis=1)) + _clusters(index.take(np.flatnonzero(anchor), axis=1))


def recover(msa: Msa, context=None) -> dict:
    """The clusters, and how much the candidate columns know of them."""
    result = dict(clusters=0.0, effective_clusters=0.0, specificity=0.0, specific_fraction=0.0,
                  neighbor_identity=0.0)
    candidates, index, labels, _, sample, neighbor = _analyze(msa)
    if len(sample) < 2 or len(candidates) == 0:
        return result
    sizes = np.bincount(labels)
    sizes = sizes[sizes > 0] / len(labels)
    result['clusters'] = float(len(sizes))
    result['effective_clusters'] = float(np.exp(-(sizes * np.log(sizes)).sum()))   # 1 if one cluster holds all rows
    explained = _explained(index, labels)
    result['specificity'] = float(explained.mean())
    result['specific_fraction'] = float((explained >= THRESHOLD).mean())
    # How much more often a sampled row holds the residue of its nearest row (on the
    # anchor columns) than that of a random other row, over the candidate columns.
    own, other = index[sample], index[neighbor]
    both = (own >= 0) & (other >= 0)
    counts = np.stack([(own == letter).sum(axis=0) for letter in range(20)])
    total = counts.sum(axis=0)
    random = (counts * (counts - 1)).sum(axis=0) / np.maximum(total * (total - 1), 1)
    same = ((own == other) & both).sum(axis=0) / np.maximum(both.sum(axis=0), 1)
    result['neighbor_identity'] = float(np.where(both.any(axis=0), same - random, 0).mean())
    return result


def remove(msa: Msa, context, rng):
    candidates, index, labels, merges, _, _ = _analyze(msa)
    explained = _explained(index, labels)
    strongest = np.argsort(-explained, kind='stable')
    columns = candidates[strongest[explained[strongest] >= THRESHOLD]]      # the strongest first
    baseline = msa.copy()
    # order[i, j]: the row (query not counted) whose cell row i holds in column j of the baseline.
    order = np.tile(np.arange(msa.rows - 1, dtype=np.int32)[:, None], (1, len(columns)))
    for j, column in enumerate(columns):
        holders = np.flatnonzero(msa.residues[1:, column] != GAP)
        order[holders, j] = rng.permutation(holders)
        baseline.residues[1:, column] = msa.residues[1:, column][order[:, j]]
        baseline.deletions[1:, column] = msa.deletions[1:, column][order[:, j]]
    return baseline, dict(labels=labels, merges=merges, columns=columns, order=order)


def inject(baseline: Msa, state: dict, parameters: dict, context, rng) -> Msa:
    labels, merges, columns, order = state['labels'], state['merges'], state['columns'], state['order']
    rows = baseline.rows - 1
    if len(labels) != rows or order.shape != (rows, len(columns)):
        raise ValueError('The baseline does not have the rows and columns of the removed signal')
    groups = merges[int(round(parameters['cluster_count'])) - 1]
    alone = np.bincount(groups[np.unique(labels)], minlength=CLUSTERS) == 1     # groups that are one cluster
    sorted_back = choose(rows, parameters['cluster_fidelity'], rng)
    exact = sorted_back & choose(rows, parameters['row_fidelity'], rng) & alone[groups[labels]]
    # Rows exchange residues inside their pool: their group, or all rows that are not sorted back.
    pool = np.where(sorted_back, groups[labels], CLUSTERS)
    result = baseline.copy()
    for j in range(int(round(parameters['column_fraction'] * len(columns)))):
        column = columns[j]
        residues, deletions = np.empty(rows, dtype=np.uint8), np.empty(rows, dtype=baseline.deletions.dtype)
        residues[order[:, j]] = baseline.residues[1:, column]       # the real column
        deletions[order[:, j]] = baseline.deletions[1:, column]
        loose = np.flatnonzero(~exact & (residues != GAP))
        source = loose[np.argsort(pool[loose], kind='stable')]
        target = loose[np.lexsort((rng.random(len(loose)), pool[loose]))]
        result.residues[1:, column], result.deletions[1:, column] = residues, deletions
        result.residues[1 + target, column] = residues[source]
        result.deletions[1 + target, column] = deletions[source]
    return result
