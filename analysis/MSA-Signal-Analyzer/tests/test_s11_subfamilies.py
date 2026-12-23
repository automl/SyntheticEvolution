"""Signal 11, subfamilies: what removing keeps, what it finds, and what each parameter does."""
import json

import numpy as np
import pytest

from conftest import load, synthetic_msa

a3m = load('a3m')
subfamilies = load('signals.s11_subfamilies')
LETTERS = load('signals.edits').LETTERS

SIZES = (1000, 600, 400)    # rows of the three planted subfamilies
MARKED = 12                 # candidate columns that tell them apart


def rng(seed=0):
    return np.random.default_rng(seed)


@pytest.fixture(scope='module')
def planted():
    """Three subfamilies of noisy copies of one sequence, each made of litters of eight rows.

    In 20 anchor and ``MARKED`` candidate columns each subfamily has two
    letters of its own, and a litter holds the same one. Returns the MSA, the
    subfamily of every non-query row and the marked candidate columns.
    """
    random = rng(2)
    sequence = ''.join(random.choice(list(a3m.AMINO_ACIDS), 120))
    msa = synthetic_msa(sequence, rows=sum(SIZES) + 1, seed=1)
    rows = msa.rows - 1
    family = np.repeat(np.arange(3), SIZES)
    anchor = subfamilies.anchor_columns(msa.columns)
    marked = np.flatnonzero(~anchor)[:MARKED]
    for column in np.concatenate([np.flatnonzero(anchor)[:20], marked]):
        letters = random.choice(LETTERS, (3, 2), replace=False)
        variant = np.repeat(random.integers(0, 2, rows // 8), 8)
        carried = (random.random(rows) < 0.9) & (msa.residues[1:, column] != a3m.GAP)
        msa.residues[1:, column][carried] = letters[family, variant][carried]
    return msa, family, marked


@pytest.fixture(scope='module')
def removed(planted):
    return subfamilies.remove(planted[0], None, rng())


def real_parameters(**changed):
    return {**{name: spec['real'] for name, spec in subfamilies.PARAMETERS.items()}, **changed}


def bound(which):
    return {name: spec[which] for name, spec in subfamilies.PARAMETERS.items()}


def recovered(removed, seed=1, **changed):
    baseline, state = removed
    return subfamilies.recover(subfamilies.inject(baseline, state, real_parameters(**changed), None, rng(seed)))


def cells(msa):
    """Per column the sorted cells (residue and deletion count) of the non-query rows."""
    return np.sort(msa.residues[1:].astype(np.int64) * 65536 + msa.deletions[1:], axis=0)


def test_parameters_have_fixed_bounds_around_the_real_value():
    assert 0 < len(subfamilies.PARAMETERS) <= 10
    for spec in subfamilies.PARAMETERS.values():
        assert spec['lower'] <= spec['real'] <= spec['upper']
        assert all(isinstance(spec[key], float) for key in ('lower', 'upper', 'real'))


def test_real_parameters_give_the_real_msa_back(planted, removed, small_msa, tmp_path):
    for msa, (baseline, state) in ((planted[0], removed), (small_msa, subfamilies.remove(small_msa, None, rng()))):
        assert len(state['columns']) > 0
        assert not np.array_equal(baseline.residues, msa.residues)
        # The state as prepare.py stores it and trial.py reads it.
        np.savez_compressed(tmp_path / 'state.npz', **state)
        with np.load(tmp_path / 'state.npz') as stored:
            state = dict(stored)
        again = subfamilies.inject(baseline, state, real_parameters(), None, rng(1))
        assert np.array_equal(again.residues, msa.residues)
        assert np.array_equal(again.deletions, msa.deletions)


def test_query_row_and_shape_never_change(planted, removed):
    msa = planted[0]
    baseline, state = removed
    for other in (baseline, subfamilies.inject(baseline, state, bound('lower'), None, rng()),
                  subfamilies.inject(baseline, state, bound('upper'), None, rng())):
        assert other.residues.shape == msa.residues.shape
        assert other.query == msa.query
        assert np.array_equal(other.deletions[0], msa.deletions[0])


def test_column_profiles_gaps_and_the_other_columns_stay_exact(planted, removed):
    msa = planted[0]
    baseline, state = removed
    mixed = dict(cluster_count=3.4, column_fraction=0.7, cluster_fidelity=0.6, row_fidelity=0.3)
    untouched = np.setdiff1d(np.arange(msa.columns), state['columns'])
    assert subfamilies.anchor_columns(msa.columns)[untouched].sum() == (msa.columns + 1) // 2
    for other in (baseline, subfamilies.inject(baseline, state, mixed, None, rng()),
                  subfamilies.inject(baseline, state, bound('lower'), None, rng())):
        assert np.array_equal(cells(other), cells(msa))
        assert np.array_equal(other.residues == a3m.GAP, msa.residues == a3m.GAP)
        assert np.array_equal(other.residues[:, untouched], msa.residues[:, untouched])
        assert np.array_equal(other.deletions[:, untouched], msa.deletions[:, untouched])
        assert not np.array_equal(other.residues, msa.residues)


def test_planted_subfamilies_and_their_columns_are_found(planted, removed):
    _, family, marked = planted
    state = removed[1]
    assert sorted(state['columns']) == sorted(marked)
    assert len(np.unique(state['labels'])) == subfamilies.CLUSTERS
    # Cut into three, the tree gives the planted subfamilies.
    groups = state['merges'][2][state['labels']]
    table = np.array([[((family == f) & (groups == g)).sum() for g in range(3)] for f in range(3)])
    assert sorted(table.argmax(axis=1)) == [0, 1, 2]
    assert table.max(axis=1).sum() > 0.98 * len(family)
    # More clusters only split them.
    assert (state['merges'][subfamilies.CLUSTERS - 1] == np.arange(subfamilies.CLUSTERS)).all()
    assert len(np.unique(state['merges'][0])) == 1


def test_after_removal_the_columns_do_not_know_the_clusters(planted, removed):
    msa = planted[0]
    baseline, state = removed
    real, without = subfamilies.recover(msa), subfamilies.recover(baseline)
    assert real['specific_fraction'] == pytest.approx(MARKED / (msa.columns // 2))
    assert real['specificity'] > 0.05
    assert without['specific_fraction'] == 0
    assert without['specificity'] < 0.1 * real['specificity']
    assert without['neighbor_identity'] < 0.2 * real['neighbor_identity']
    # The clusters are those of the real MSA, and nothing is left to remove.
    assert (without['clusters'], without['effective_clusters']) == (real['clusters'], real['effective_clusters'])
    again = subfamilies.remove(baseline, None, rng(1))[1]
    assert np.array_equal(again['labels'], state['labels'])
    assert len(again['columns']) == 0
    assert subfamilies.recover(subfamilies.inject(baseline, state, bound('lower'), None, rng())) == pytest.approx(
        without, abs=0.01)


def test_columns_shuffled_one_by_one_are_at_chance_level(planted):
    shuffled = load('signals.edits').shuffle_columns(planted[0], rng())
    for rows in (shuffled.rows, 200, 30):
        runs = [subfamilies.recover(shuffled.subsample(rows, rng(seed))) for seed in range(4)]
        assert np.mean([run['specificity'] for run in runs]) == pytest.approx(0, abs=0.01)
        assert np.mean([run['neighbor_identity'] for run in runs]) == pytest.approx(0, abs=0.02)


def test_cluster_count_keeps_that_many_clusters_apart(planted, removed):
    real = subfamilies.recover(planted[0])
    one, two, three = (recovered(removed, cluster_count=count)['specificity'] for count in (1, 2, 3))
    assert one < 0.1 * real['specificity']
    assert one + 0.2 * real['specificity'] < two < three - 0.2 * real['specificity']
    # There are three subfamilies: the further cuts tell nothing more about the columns.
    assert three == pytest.approx(real['specificity'], rel=0.1)
    assert recovered(removed, cluster_count=2.4) == recovered(removed, cluster_count=2)


def test_column_fraction_sorts_the_strongest_columns_back(planted, removed):
    msa = planted[0]
    baseline, state = removed
    half = subfamilies.inject(baseline, state, real_parameters(column_fraction=0.5), None, rng(1))
    back, shuffled = state['columns'][:MARKED // 2], state['columns'][MARKED // 2:]
    assert np.array_equal(half.residues[:, back], msa.residues[:, back])
    assert np.array_equal(half.deletions[:, back], msa.deletions[:, back])
    assert np.array_equal(half.residues[:, shuffled], baseline.residues[:, shuffled])
    assert subfamilies.recover(half)['specific_fraction'] == pytest.approx(
        0.5 * subfamilies.recover(msa)['specific_fraction'])


def test_cluster_fidelity_is_the_share_of_rows_sorted_back(planted, removed):
    real = subfamilies.recover(planted[0])
    none, half = (recovered(removed, cluster_fidelity=share) for share in (0.0, 0.5))
    assert none['specificity'] < 0.1 * real['specificity']
    assert none['specificity'] + 0.1 * real['specificity'] < half['specificity'] < 0.7 * real['specificity']
    assert none['neighbor_identity'] < half['neighbor_identity'] < real['neighbor_identity']


def test_row_fidelity_keeps_the_clusters_without_the_exact_rows(planted, removed):
    msa = planted[0]
    baseline, state = removed
    real = subfamilies.recover(msa)
    loose = subfamilies.inject(baseline, state, real_parameters(row_fidelity=0.0), None, rng(1))
    assert not np.array_equal(loose.residues, msa.residues)
    # Every cluster holds the residues it held: the columns know the clusters as before.
    for column in state['columns'][:3]:
        for cluster in range(subfamilies.CLUSTERS):
            members = 1 + np.flatnonzero(state['labels'] == cluster)
            assert np.array_equal(np.sort(loose.residues[members, column]), np.sort(msa.residues[members, column]))
    measured = subfamilies.recover(loose)
    # (Up to the chance level, which is estimated on shuffled labels.)
    assert measured['specificity'] == pytest.approx(real['specificity'], rel=0.01)
    assert measured['specific_fraction'] == real['specific_fraction']
    # A row no longer holds what its twin holds.
    half = recovered(removed, row_fidelity=0.5)
    assert measured['neighbor_identity'] < half['neighbor_identity'] < real['neighbor_identity']
    assert measured['neighbor_identity'] < 0.8 * real['neighbor_identity']


def test_the_same_seed_gives_the_same_msa(planted):
    msa = planted[0]
    baseline, state = subfamilies.remove(msa, None, rng(3))
    again, _ = subfamilies.remove(msa, None, rng(3))
    other, _ = subfamilies.remove(msa, None, rng(4))
    assert np.array_equal(baseline.residues, again.residues) and np.array_equal(baseline.deletions, again.deletions)
    assert not np.array_equal(baseline.residues, other.residues)
    middle = {name: (spec['lower'] + spec['upper']) / 4 for name, spec in subfamilies.PARAMETERS.items()}
    first = subfamilies.inject(baseline, state, middle, None, rng(5))
    second = subfamilies.inject(baseline, state, middle, None, rng(5))
    third = subfamilies.inject(baseline, state, middle, None, rng(6))
    assert np.array_equal(first.residues, second.residues) and np.array_equal(first.deletions, second.deletions)
    assert not np.array_equal(first.residues, third.residues)


def test_recover_works_on_any_msa(planted, removed, small_msa, real_msa):
    msa = planted[0]
    baseline, state = removed
    injected = subfamilies.inject(baseline, state, real_parameters(cluster_fidelity=0.5), None, rng())
    query_only = a3m.Msa(msa.residues[:1], msa.deletions[:1])
    one_column = a3m.Msa(msa.residues[:, :1], msa.deletions[:, :1])
    several = [query_only, one_column, small_msa, real_msa]
    several += [injected.subsample(rows, rng(rows)) for rows in (2, 3, 8, 9, 40)]
    several += [small_msa.subsample(8, rng(seed)) for seed in range(5)]
    for other in several:
        measured = subfamilies.recover(other)
        assert set(measured) == set(subfamilies.recover(msa))
        assert all(isinstance(value, float) and np.isfinite(value) for value in measured.values())
        json.dumps(measured)
    assert set(subfamilies.recover(query_only).values()) == {0.0}


def test_remove_and_inject_work_on_an_msa_without_subfamilies(planted):
    msa = planted[0]
    for rows in (1, 2, 9):
        few = a3m.Msa(msa.residues[:rows].copy(), msa.deletions[:rows].copy())
        baseline, state = subfamilies.remove(few, None, rng())
        # Fewer than two rows per cluster: one cluster, and no column to shuffle.
        assert len(state['columns']) == 0 and not state['labels'].any()
        assert subfamilies.recover(few)['clusters'] == (rows > 2)
        for which in ('lower', 'upper', 'real'):
            again = subfamilies.inject(baseline, state, bound(which), None, rng())
            assert again.residues.shape == few.residues.shape and again.query == few.query
        assert np.array_equal(again.residues, few.residues) and np.array_equal(again.deletions, few.deletions)


def test_inject_refuses_another_baseline(planted, removed):
    msa = planted[0]
    with pytest.raises(ValueError):
        subfamilies.inject(a3m.Msa(msa.residues[:50], msa.deletions[:50]), removed[1], real_parameters(), None, rng())
