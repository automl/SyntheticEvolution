"""Scoring objectives for RNA structure prediction.

The default objective is the existing pair-level F1 loss.  The optional
``wl`` objective is an implementation of Weisfeiler-Lehman (WL) graph-kernel score
based on evaluate_secondary_structure_data.py in this repo:

* each RNA position is a graph vertex;
* an edge represents a predicted/target base pair;
* vertices use their position as the default label;
* the normalized GraKeL ``WeisfeilerLehman`` kernel is used with a
  ``VertexHistogram`` base kernel and five WL iterations;
* the kernel similarity is converted to a minimization loss as ``1 - score``.

GraKeL is imported lazily so that the existing F1 objective remains usable in
environments where the optional WL dependency is not installed.

The ``tm`` objective compares the predicted 3D model with the row's
``reference`` structure using USalign, as evaluation/extractEvalMetrics.py does.
The ``lddt`` objective compares their C-alpha distance matrices (lDDT-Ca).
"""

import math
import subprocess
from pathlib import Path
from typing import Iterable

from hpo.pipeline.extraction import THREE_TO_ONE
from hpo.pipeline.run import ROOT, repo_path


SCORING_OBJECTIVES = ("f1", "f1_soft", "f1_weighted", "wl", "tm", "lddt")
# Linux build of evaluation/USalign/USalign.cpp (the binary committed there is
# for macOS); /USalign/ is gitignored. See hpo/README.md, "Scoring".
USALIGN = ROOT / "USalign" / "USalign"
DEFAULT_WL_ITERATIONS = 5
# Soft F1: a pair off by d = |i - i'| + |j - j'| nucleotides earns 1 - d / 4.
SOFT_F1_CUTOFF = 4
# lDDT: reference pairs closer than 15 A, distance errors under 0.5 / 1 / 2 / 4 A.
LDDT_INCLUSION_RADIUS = 15.0
LDDT_THRESHOLDS = (0.5, 1.0, 2.0, 4.0)


def score_pairs(target, predicted):
    """Compare predicted base pairs with the target structure using F1.

    Pair order, duplicate pairs, and interaction types are ignored. Both
    inputs are converted to sets of zero-based ``(i, j)`` pairs. The counts
    are defined as:

    * ``tp``: pairs present in both target and prediction
    * ``fp``: predicted pairs absent from the target
    * ``fn``: target pairs missing from the prediction

    The F1 score is calculated as ``2 * tp / (2 * tp + fp + fn)``. If both
    sets are empty, the prediction is considered perfect and ``f1`` is ``1``.
    The returned loss is ``1 - f1``, so lower loss is better.
    """
    target, predicted = set(target), set(predicted)

    tp = len(target & predicted)
    fp, fn = len(predicted - target), len(target - predicted)
    f1 = 2 * tp / (2 * tp + fp + fn) if target or predicted else 1.0
    return dict(tp=tp, fp=fp, fn=fn, f1=f1, loss=1.0 - f1)


def score_soft_pairs(target, predicted, cutoff=SOFT_F1_CUTOFF):
    """F1 that gives partial credit to slipped pairs.

    Target and predicted pairs are matched one to one so that the total credit
    is maximal. A matched pair whose positions differ by
    ``d = |i - i'| + |j - j'|`` earns ``max(0, 1 - d / cutoff)``: 1 when exact,
    0.75 / 0.5 / 0.25 when 1 / 2 / 3 nucleotides off (default cutoff 4).
    ``f1 = 2 * credit / (len(target) + len(predicted))``, so without slipped
    pairs it equals ``score_pairs``. Both empty counts as perfect.
    """
    import numpy as np
    from scipy.optimize import linear_sum_assignment

    target, predicted = sorted(set(target)), sorted(set(predicted))
    credit = 0.0
    if target and predicted:
        distance = np.abs(np.array(target)[:, None] - np.array(predicted)[None]).sum(-1)
        earned = np.clip(1 - distance / cutoff, 0, None)
        rows, cols = linear_sum_assignment(earned, maximize=True)
        credit = float(earned[rows, cols].sum())
    f1 = 2 * credit / (len(target) + len(predicted)) if target or predicted else 1.0
    return dict(credit=credit, f1=f1, loss=1.0 - f1)


def score_weighted_pairs(weighted_target, predicted):
    """F1 in which every target pair carries its own weight.

    ``weighted_target`` is the row's ``pair_weights``: ``[[i, j, weight], ...]`` with one
    positive weight per target pair. The weights are normalised to mean 1 per RNA, so a
    false pair (weight 1) costs what an average target pair costs and the loss stays in
    [0, 1]; with uniform weights this is exactly ``score_pairs``.

    The point is that pairs do not contribute equally to the 3D fold: per RNA, the change
    in TM-score tracks the recall of non-canonical tertiary pairs (rho +0.56 to +0.62) and
    hardly that of stem pairs (+0.11); see bachelor_thesis experiments/rand_long/v2/
    eval_3d_pairtypes. Weighting them equally is what makes a 2D score blind to 3D quality.
    """
    target = {}
    for i, j, weight in weighted_target:
        i, j = (int(i), int(j)) if int(i) < int(j) else (int(j), int(i))
        if not math.isfinite(weight) or weight <= 0:
            raise ValueError(f"Pair weight for {(i, j)} must be finite and positive")
        target[(i, j)] = float(weight)
    predicted = {(min(a, b), max(a, b)) for a, b in predicted}
    if not target:
        f1 = 1.0 if not predicted else 0.0
        return dict(tp=0.0, fp=float(len(predicted)), fn=0.0, f1=f1, loss=1.0 - f1)

    scale = len(target) / sum(target.values())
    tp = sum(weight for pair, weight in target.items() if pair in predicted) * scale
    fn = sum(weight for pair, weight in target.items() if pair not in predicted) * scale
    fp = float(len(predicted - target.keys()))
    f1 = 2 * tp / (2 * tp + fp + fn)
    return dict(tp=tp, fp=fp, fn=fn, f1=f1, loss=1.0 - f1)


def _pairs_to_graph_matrix(pairs: Iterable[tuple[int, int]], length: int):
    """Build the symmetric base-pair adjacency matrix used by the reference."""
    import numpy as np

    matrix = np.zeros((length, length), dtype=int)
    for a, b in pairs:
        matrix[a, b] = 1
        matrix[b, a] = 1
    return matrix


def _mat_to_graph(matrix, node_labels=None):
    """Convert an adjacency matrix to the GraKeL graph used by the reference."""
    try:
        from grakel import Graph
    except ImportError as exc:
        raise RuntimeError(
            "The 'wl' scoring objective requires GraKeL. Install the project "
            "dependency before running trials with scoring_objective: wl."
        ) from exc

    if node_labels is None:
        node_labels = {i: str(i) for i in range(matrix.shape[0])}

    return Graph(
        initialization_object=matrix.astype(int),
        node_labels=node_labels,
    )


def _get_wl_kernel(*, n_iter=DEFAULT_WL_ITERATIONS, normalize=True):
    """Create the same GraKeL WL kernel as the reference implementation."""
    try:
        from grakel.kernels import WeisfeilerLehman, VertexHistogram
    except ImportError as exc:
        raise RuntimeError(
            "The 'wl' scoring objective requires GraKeL. Install the project "
            "dependency before running trials with scoring_objective: wl."
        ) from exc

    return WeisfeilerLehman(
        n_iter=n_iter,
        normalize=normalize,
        base_graph_kernel=VertexHistogram,
    )


def score_wl(target, predicted, length, *, n_iter=DEFAULT_WL_ITERATIONS):
    """Score two RNA structures with the normalized WL graph kernel.

    This mirrors the reference's ``graph_distance_score_from_matrices``:
    the target graph is fitted first and the predicted graph is then passed to
    ``transform``.  The returned ``wl`` value is therefore a kernel similarity
    (higher is better), while ``loss`` converts it to the minimization form
    expected by the HPO pipeline.
    """
    target = set(target)
    predicted = set(predicted)

    target_graph = _mat_to_graph(_pairs_to_graph_matrix(target, length))
    predicted_graph = _mat_to_graph(_pairs_to_graph_matrix(predicted, length))

    kernel = _get_wl_kernel(n_iter=n_iter, normalize=True)
    kernel.fit_transform([target_graph])
    similarity = float(kernel.transform([predicted_graph])[0][0])

    return {
        "wl": similarity,
        "loss": 1.0 - similarity,
    }


def score_tm(model, reference, usalign=USALIGN):
    """TM-score of a predicted model against a reference structure (USalign).

    ``-TMscore 5`` superposes the residues that a sequence alignment matches.
    Structural alignment (USalign's default) would also match residues shifted
    along the sequence and score a model with a register shift almost 1. The
    reference may number its residues differently or lack some (e.g. dropped
    low-pLDDT residues); the TM-score is normalized by its length. Every
    reference residue must align to the same residue type, otherwise the
    reference does not belong to the sequence.
    """
    output = subprocess.run(
        [str(usalign), str(model), str(reference), "-TMscore", "5", "-outfmt", "2"],
        capture_output=True, text=True, check=True, timeout=120,
    ).stdout
    # Columns: chain1 chain2 TM1 TM2 RMSD ID1 ID2 IDali L1 L2 Lali
    fields = output.strip().splitlines()[-1].split("\t")
    tm, rmsd, identity = float(fields[3]), float(fields[4]), float(fields[6])
    if identity != 1.0:
        raise ValueError(
            f"Reference {reference} does not match the predicted sequence: "
            f"{identity:.3f} of its residues align to the same residue type"
        )
    return dict(tm=tm, rmsd=rmsd, loss=1.0 - tm)


def ca_positions(structure, sequence):
    """Sequence positions and C-alpha coordinates of a structure's residues.

    Reads the first chain of the first model (PDB for ``.pdb``, else mmCIF).
    Residue numbers may start anywhere (PDB numbering); missing residues and
    residues without a C-alpha are left out. The numbers must match the
    sequence, residue types included, with exactly one shift; otherwise the
    structure does not belong to the sequence.
    """
    import numpy as np
    from Bio.PDB import MMCIFParser, PDBParser

    parser = PDBParser if Path(structure).suffix.lower() == ".pdb" else MMCIFParser
    chain = next(iter(parser(QUIET=True).get_structure("s", str(structure))[0]))
    residues = [r for r in chain if r.id[0] == " " and "CA" in r]
    numbers = [r.id[1] for r in residues]
    codes = [THREE_TO_ONE.get(r.get_resname().upper()) for r in residues]
    shifts = [
        shift for shift in range(numbers[0] - len(sequence) + 1, numbers[0] + 1)
        if all(0 <= n - shift < len(sequence) and sequence[n - shift] == c
               for n, c in zip(numbers, codes))
    ] if residues else []
    if len(shifts) != 1:
        raise ValueError(f"{structure} does not match the predicted sequence by residue number")
    return [n - shifts[0] for n in numbers], np.array([r["CA"].coord for r in residues], float)


def score_lddt(model, reference, sequence):
    """lDDT-Ca of a predicted model against a reference structure.

    Superposition-free (Mariani et al. 2013, as AlphaFold's lddt.py): every
    pair of reference C-alpha atoms closer than 15 A is checked against the
    thresholds 0.5 / 1 / 2 / 4 A on ``|d_model - d_reference|``; lDDT is the
    fraction passed over all pairs and thresholds. Only residues present in the
    reference are scored (see ``ca_positions``); the model must be complete.
    """
    import numpy as np

    model_positions, model_ca = ca_positions(model, sequence)
    if model_positions != list(range(len(sequence))):
        raise ValueError(f"Model {model} lacks residues or their C-alpha atoms")
    positions, reference_ca = ca_positions(reference, sequence)
    model_ca = model_ca[positions]

    def distances(ca):
        return np.linalg.norm(ca[:, None] - ca[None], axis=-1)

    d_reference = distances(reference_ca)
    scored = (d_reference < LDDT_INCLUSION_RADIUS) & ~np.eye(len(positions), dtype=bool)
    error = np.abs(distances(model_ca) - d_reference)[scored]
    lddt = float(np.mean([error < threshold for threshold in LDDT_THRESHOLDS]))
    return dict(lddt=lddt, loss=1.0 - lddt)


def aggregate(scores):
    """Return the arithmetic mean of finite per-RNA losses.

    Every score dictionary must contain a finite ``loss`` value. The dataset
    objective is ``sum(losses) / number_of_RNAs`` and gives every RNA equal
    weight. Empty or non-finite input is rejected.
    """
    values = [s["loss"] for s in scores]
    if not values or not all(math.isfinite(x) for x in values):
        raise ValueError("Require a finite score for every RNA")
    return sum(values) / len(values)


def score_row(row, predicted, *, objective="f1", wl_iterations=DEFAULT_WL_ITERATIONS, model=None):
    """Score one dataset row using the selected objective.

    ``objective='f1'`` preserves the existing behavior, ``objective='f1_soft'``
    gives partial credit to slipped pairs, ``objective='f1_weighted'`` weights every
    target pair by the row's ``pair_weights``, ``objective='wl'`` uses the
    reference GraKeL Weisfeiler-Lehman graph kernel, and ``objective='tm'`` and
    ``objective='lddt'`` compare the predicted ``model`` file with the row's
    reference structure.
    """
    if objective == "tm":
        return score_tm(model, repo_path(row["reference"]))

    if objective == "lddt":
        return score_lddt(model, repo_path(row["reference"]), row["sequence"])

    if objective == "f1":
        return score_pairs(map(tuple, row["pairs"]), predicted)

    if objective == "f1_soft":
        return score_soft_pairs(map(tuple, row["pairs"]), predicted)

    if objective == "f1_weighted":
        # A row without pairs needs no weights; validate_config_for_dataset requires
        # them for every row that has pairs, before anything is submitted.
        return score_weighted_pairs(row.get("pair_weights", []), predicted)

    if objective == "wl":
        return score_wl(
            map(tuple, row["pairs"]),
            predicted,
            len(row["sequence"]),
            n_iter=wl_iterations,
        )

    raise ValueError(
        f"Unknown scoring objective {objective!r}; expected one of "
        f"{', '.join(SCORING_OBJECTIVES)}"
    )
