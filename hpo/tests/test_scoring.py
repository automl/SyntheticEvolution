"""Scoring objectives (F1, soft F1, Weisfeiler-Lehman, TM-score, lDDT) and the dataset loss."""
import os

import numpy as np
import pytest

from hpo.pipeline.scoring import (
    USALIGN, aggregate, score_lddt, score_pairs, score_row, score_soft_pairs, score_tm,
    score_weighted_pairs, score_wl,
)


# ---- weighted F1 ------------------------------------------------------------

def test_weighted_f1_equals_f1_when_every_weight_is_equal():
    target, predicted = [(0, 14), (1, 13), (7, 12)], [(0, 14), (1, 13), (2, 12)]
    weighted = score_weighted_pairs([[i, j, 3.0] for i, j in target], predicted)
    assert weighted['loss'] == pytest.approx(score_pairs(target, predicted)['loss'])


def test_weighted_f1_punishes_a_missed_heavy_pair_more():
    target = [(0, 14), (1, 13), (7, 12)]
    weights = {(0, 14): 1.0, (1, 13): 1.0, (7, 12): 4.0}
    heavy_missed = score_weighted_pairs(
        [[i, j, weights[(i, j)]] for i, j in target], [(0, 14), (1, 13)])
    light_missed = score_weighted_pairs(
        [[i, j, weights[(i, j)]] for i, j in target], [(0, 14), (7, 12)])
    assert heavy_missed['loss'] > light_missed['loss']


@pytest.mark.parametrize('target,predicted,loss', [
    ([], [], 0),
    ([[0, 1, 2.0]], [], 1),
    ([], [(0, 1)], 1),
])
def test_weighted_f1_edge_cases(target, predicted, loss):
    assert score_weighted_pairs(target, predicted)['loss'] == pytest.approx(loss)


def test_weighted_f1_rejects_a_nonpositive_weight():
    with pytest.raises(ValueError):
        score_weighted_pairs([[0, 1, 0.0]], [(0, 1)])


def test_score_row_uses_the_rows_pair_weights():
    row = {'pairs': [[0, 14], [1, 13]], 'pair_weights': [[0, 14, 1.0], [1, 13, 4.0]],
           'sequence': 'A' * 15}
    assert score_row(row, [(0, 14)], objective='f1_weighted')['loss'] == pytest.approx(
        1 - 2 * 0.4 / (2 * 0.4 + 0 + 1.6))


# ---- F1 ---------------------------------------------------------------------

def test_f1_counts_pairs_and_loss_is_one_minus_f1():
    predicted = [(0, 14), (1, 13), (2, 12), (3, 11), (4, 10), (5, 9)]
    score = score_pairs({(0, 14), (1, 13), (7, 12)}, predicted)
    assert (score['tp'], score['fp'], score['fn']) == (2, 4, 1)
    assert score['loss'] == pytest.approx(5 / 9)


@pytest.mark.parametrize('target,predicted,loss', [
    ([], [], 0),          # nothing to find, nothing predicted
    ([(0, 1)], [], 1),    # missed pair
    ([], [(0, 1)], 1),    # spurious pair
])
def test_f1_empty_cases(target, predicted, loss):
    assert score_pairs(target, predicted)['loss'] == loss


# ---- Soft F1 ----------------------------------------------------------------

HELIX = {(0, 20), (1, 19), (2, 18)}


@pytest.mark.parametrize('slip,f1', [(0, 1), (1, .75), (2, .5), (3, .25), (4, 0), (6, 0)])
def test_soft_f1_drops_gradually_with_slippage(slip, f1):
    slipped = {(i, j - slip) for i, j in HELIX}
    assert score_soft_pairs(HELIX, slipped)['f1'] == pytest.approx(f1)


@pytest.mark.parametrize('predicted', [
    set(), {(0, 20)}, {(0, 20), (1, 19), (2, 18), (5, 9)}, {(0, 12), (5, 9)}, {(3, 15)},
])
def test_soft_f1_equals_f1_without_slipped_pairs(predicted):
    assert score_soft_pairs(HELIX, predicted)['f1'] == pytest.approx(score_pairs(HELIX, predicted)['f1'])


def test_soft_f1_matches_each_pair_at_most_once():
    # One predicted pair next to two target pairs earns credit only once.
    assert score_soft_pairs({(0, 20), (1, 20)}, {(0, 19)})['credit'] == .75


def test_soft_f1_objective():
    row = dict(sequence='A' * 21, pairs=[list(p) for p in HELIX])
    assert score_row(row, {(i, j - 1) for i, j in HELIX}, objective='f1_soft')['loss'] == pytest.approx(.25)
    assert score_soft_pairs([], [])['f1'] == 1


def test_scoring_uses_the_explicit_pairs_not_the_generator_interactions():
    row = dict(sequence='ACGU', pairs=[[0, 3], [1, 2]], interactions=[[0, 1, .2]])
    assert score_row(row, {(0, 3), (0, 1)}) == dict(tp=1, fp=1, fn=1, f1=.5, loss=.5)


def test_unknown_objective_is_rejected():
    with pytest.raises(ValueError):
        score_row(dict(sequence='ACGU', pairs=[]), set(), objective='not-an-objective')


# ---- Weisfeiler-Lehman ------------------------------------------------------

@pytest.mark.parametrize('pairs', [{(0, 3)}, set()], ids=['paired', 'unpaired'])
def test_wl_identical_structures_have_zero_loss(pairs):
    metrics = score_row(dict(sequence='ACGU', pairs=list(pairs)), pairs, objective='wl')
    assert (metrics['wl'], metrics['loss']) == (pytest.approx(1.0), pytest.approx(0.0))


def test_wl_is_symmetric():
    forward = score_wl({(0, 3)}, {(0, 2)}, length=4)
    reverse = score_wl({(0, 2)}, {(0, 3)}, length=4)
    assert forward == pytest.approx(reverse)


@pytest.mark.parametrize('n_iter', [1, 5])
def test_wl_matches_the_reference_grakel_implementation(n_iter):
    """Compare against GraKeL directly, including the iteration count."""
    from grakel import Graph
    from grakel.kernels import VertexHistogram, WeisfeilerLehman

    target, predicted, length = {(0, 4)}, {(0, 3)}, 5

    def graph(pairs):
        matrix = np.zeros((length, length), dtype=int)
        for a, b in pairs:
            matrix[a, b] = matrix[b, a] = 1
        return Graph(initialization_object=matrix, node_labels={i: str(i) for i in range(length)})

    kernel = WeisfeilerLehman(n_iter=n_iter, normalize=True, base_graph_kernel=VertexHistogram)
    kernel.fit_transform([graph(target)])
    expected = float(kernel.transform([graph(predicted)])[0][0])

    actual = score_wl(target, predicted, length=length, n_iter=n_iter)
    assert actual['wl'] == pytest.approx(expected)
    assert actual['loss'] == pytest.approx(1.0 - expected)
    assert actual['wl'] < 1.0


# ---- TM-score ---------------------------------------------------------------

needs_usalign = pytest.mark.skipif(
    not os.access(USALIGN, os.X_OK) or USALIGN.read_bytes()[:4] != b'\x7fELF',
    reason=f'no Linux USalign at {USALIGN} (see hpo/README.md, Scoring)',
)
SEQUENCE = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ'
THREE = dict(zip('ACDEFGHIKLMNPQRSTVWY', 'ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU '
                                         'MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split()))
# A random C-alpha trace (3.8 A steps): unlike a helix, a shifted copy does not fit it.
_steps = np.random.default_rng(0).normal(size=(len(SEQUENCE), 3))
TRACE = np.cumsum(3.8 * _steps / np.linalg.norm(_steps, axis=1, keepdims=True), axis=0)


def ca_pdb(path, sequence=SEQUENCE, coordinates=TRACE, numbers=None):
    """A C-alpha-only PDB file of chain A."""
    numbers = numbers or range(1, len(sequence) + 1)
    path.write_text(''.join(
        f'ATOM  {serial:5d}  CA  {THREE[code]} A{number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n'
        for serial, (code, number, (x, y, z)) in enumerate(zip(sequence, numbers, coordinates), 1)
    ) + 'END\n')
    return path


def ca_cif(path, **kwargs):
    """The chain of ``ca_pdb`` as mmCIF, the format of AF3's models."""
    from Bio.PDB import MMCIFIO, PDBParser
    writer = MMCIFIO()
    writer.set_structure(PDBParser(QUIET=True).get_structure('m', str(ca_pdb(path.with_suffix('.pdb'), **kwargs))))
    writer.save(str(path))
    return path


# Experimental references as in bachelorthesis-docs datasets/casp_20: PDB files
# numbered 1.. along the sequence, without the unresolved residues (here the
# first two and 10-15). The models are complete AF3 mmCIF files.
RESOLVED = [i for i in range(len(SEQUENCE)) if not (i < 2 or 10 <= i < 16)]
NOISY = TRACE + np.random.default_rng(1).normal(scale=2.0, size=TRACE.shape)


def resolved_reference(path):
    return ca_pdb(path, ''.join(SEQUENCE[i] for i in RESOLVED), TRACE[RESOLVED], [i + 1 for i in RESOLVED])


@needs_usalign
def test_tm_of_an_mmcif_model_against_a_pdb_reference_with_unresolved_residues(tmp_path):
    pytest.importorskip('Bio')      # ca_cif writes the model with Bio.PDB, as the lddt tests do
    reference = resolved_reference(tmp_path / 'reference.pdb')
    assert score_tm(ca_cif(tmp_path / 'model.cif'), reference)['tm'] == pytest.approx(1.0)
    assert score_tm(ca_cif(tmp_path / 'noisy.cif', coordinates=NOISY), reference)['tm'] < 0.9


@needs_usalign
def test_tm_of_the_reference_itself_is_one(tmp_path):
    reference = ca_pdb(tmp_path / 'reference.pdb')
    metrics = score_row(dict(reference=str(reference)), set(), objective='tm',
                        model=ca_pdb(tmp_path / 'model.pdb'))
    assert (metrics['tm'], metrics['loss']) == (pytest.approx(1.0), pytest.approx(0.0))


@needs_usalign
def test_tm_matches_residues_by_sequence_not_by_number(tmp_path):
    # PDB numbering starting at 3, low-pLDDT residues 10-15 dropped: still a perfect model.
    kept = [i for i in range(len(SEQUENCE)) if not 10 <= i < 16]
    reference = ca_pdb(tmp_path / 'reference.pdb', ''.join(SEQUENCE[i] for i in kept),
                       TRACE[kept], [i + 3 for i in kept])
    assert score_tm(ca_pdb(tmp_path / 'model.pdb'), reference)['tm'] == pytest.approx(1.0)


@needs_usalign
def test_tm_punishes_a_register_shift(tmp_path):
    # Every residue sits where its fourth neighbour belongs. A structural alignment
    # would match the shifted residues and score this close to 1.
    shifted = np.concatenate([TRACE[4:], TRACE[-1] + np.arange(1, 5)[:, None] * 3.8 * np.eye(3)[0]])
    metrics = score_tm(ca_pdb(tmp_path / 'model.pdb', coordinates=shifted), ca_pdb(tmp_path / 'reference.pdb'))
    assert metrics['tm'] < 0.5


@needs_usalign
def test_tm_rejects_a_reference_of_another_sequence(tmp_path):
    other = ca_pdb(tmp_path / 'reference.pdb', 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVW')
    with pytest.raises(ValueError, match='does not match'):
        score_tm(ca_pdb(tmp_path / 'model.pdb'), other)


# ---- lDDT -------------------------------------------------------------------

def line(xs):
    return [(x, 0.0, 0.0) for x in xs]


def test_lddt_of_the_reference_itself_is_one(tmp_path):
    pytest.importorskip('Bio')
    reference = ca_pdb(tmp_path / 'reference.pdb')
    metrics = score_row(dict(reference=str(reference), sequence=SEQUENCE), set(), objective='lddt',
                        model=ca_pdb(tmp_path / 'model.pdb'))
    assert (metrics['lddt'], metrics['loss']) == (pytest.approx(1.0), pytest.approx(0.0))


def test_lddt_scores_distance_errors_within_the_inclusion_radius(tmp_path):
    pytest.importorskip('Bio')
    # Residue 3 moved by 1 A: its 6 ordered pairs pass only the 2 and 4 A thresholds
    # (0.5), the other 6 pass all (1). Residue 4 is farther than 15 A from every
    # reference residue, so its large error is not scored.
    reference = ca_pdb(tmp_path / 'reference.pdb', 'MKTAY', line([0, 4, 8, 12, 40]))
    model = ca_pdb(tmp_path / 'model.pdb', 'MKTAY', line([0, 4, 8, 13, 100]))
    assert score_lddt(model, reference, 'MKTAY')['lddt'] == pytest.approx(0.75)


def test_lddt_matches_residues_by_number_with_one_shift(tmp_path):
    pytest.importorskip('Bio')
    # PDB numbering starting at 3, low-pLDDT residues 10-15 dropped: still a perfect model.
    kept = [i for i in range(len(SEQUENCE)) if not 10 <= i < 16]
    reference = ca_pdb(tmp_path / 'reference.pdb', ''.join(SEQUENCE[i] for i in kept),
                       TRACE[kept], [i + 3 for i in kept])
    assert score_lddt(ca_pdb(tmp_path / 'model.pdb'), reference, SEQUENCE)['lddt'] == pytest.approx(1.0)


def test_lddt_of_an_mmcif_model_against_a_pdb_reference_with_unresolved_residues(tmp_path):
    pytest.importorskip('Bio')
    reference = resolved_reference(tmp_path / 'reference.pdb')
    assert score_lddt(ca_cif(tmp_path / 'model.cif'), reference, SEQUENCE)['lddt'] == pytest.approx(1.0)
    assert score_lddt(ca_cif(tmp_path / 'noisy.cif', coordinates=NOISY), reference, SEQUENCE)['lddt'] < 0.9


def test_lddt_punishes_a_register_shift(tmp_path):
    pytest.importorskip('Bio')
    shifted = np.concatenate([TRACE[4:], TRACE[-1] + np.arange(1, 5)[:, None] * 3.8 * np.eye(3)[0]])
    metrics = score_lddt(ca_pdb(tmp_path / 'model.pdb', coordinates=shifted),
                         ca_pdb(tmp_path / 'reference.pdb'), SEQUENCE)
    assert metrics['lddt'] < 0.5


def test_lddt_rejects_a_reference_of_another_sequence_and_an_incomplete_model(tmp_path):
    pytest.importorskip('Bio')
    model = ca_pdb(tmp_path / 'model.pdb')
    other = ca_pdb(tmp_path / 'other.pdb', 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVW')
    with pytest.raises(ValueError, match='does not match'):
        score_lddt(model, other, SEQUENCE)
    incomplete = ca_pdb(tmp_path / 'incomplete.pdb', SEQUENCE[:-1])
    with pytest.raises(ValueError, match='lacks residues'):
        score_lddt(incomplete, model, SEQUENCE)


# ---- Dataset loss -----------------------------------------------------------

def test_dataset_loss_weights_each_rna_equally():
    large = score_pairs([(i, i + 10) for i in range(10)], [(i, i + 10) for i in range(10)])
    small = score_pairs([(0, 1)], [])
    assert aggregate([large, small]) == pytest.approx(0.5)


@pytest.mark.parametrize('scores', [
    [],
    [{'loss': 0.2}, {'loss': float('nan')}],
    [{'loss': 0.2}, {'loss': float('inf')}],
    [{'loss': 0.2}, {'loss': -float('inf')}],
], ids=['empty', 'nan', 'inf', '-inf'])
def test_dataset_loss_rejects_empty_or_nonfinite_scores(scores):
    with pytest.raises(ValueError):
        aggregate(scores)
