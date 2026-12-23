"""Signal 10: the stripes of the coupling map."""
import numpy as np
import pytest

from conftest import load
from test_s01_covariation import (HELIX, LADDER, LONE, PLANTED, at, cells, check_any_msa, check_corners,
                                  check_shallow, information, planted, rng, same)

signal = load('signals.s10_stripes')


@pytest.fixture(scope='module')
def msa():
    return planted(PLANTED)


@pytest.fixture(scope='module')
def removed(msa):
    return signal.remove(msa, None, rng())


def inject(removed, seed=1, **changed):
    return signal.inject(*removed, at(signal, **changed), None, rng(seed))


def by_chance(found):
    """No more than three of the strongest pairs of an MSA without the stripes line up."""
    return found['stripes'] <= 1 and found['stripe_share'] <= 3 / 60 + 1e-9


def coupled(edited, msa, pairs):
    """Which of the pairs have at least half of their real coupling."""
    return [information(edited, [pair]) > 0.5 * information(msa, [pair]) for pair in pairs]


def test_stripes_are_runs_along_a_diagonal_or_an_antidiagonal():
    diagonal = [(10, 14), (11, 15), (13, 17), (14, 18)]         # one pair missing
    antidiagonal = [(30, 50), (31, 49), (32, 48)]
    other = [(0, 9), (1, 10), (4, 13), (20, 40), (21, 39), (2, 60)]      # too short, or too far apart
    pairs = np.array(other[:3] + antidiagonal + diagonal + other[3:])
    stripe, is_antidiagonal = signal.find_stripes(pairs)
    assert is_antidiagonal.tolist() == [False, True]
    assert {tuple(pair) for pair in pairs[stripe == 0]} == set(diagonal)
    assert {tuple(pair) for pair in pairs[stripe == 1]} == set(antidiagonal)
    assert (stripe >= 0).sum() == 7
    assert len(signal.find_stripes(pairs[:0])[1]) == 0


def test_the_planted_stripes_are_found(msa, removed):
    found = signal.recover(msa)
    assert found['stripes'] == 2 and found['stripe_length'] == 7.5
    assert found['diagonal_share'] == pytest.approx(len(HELIX) / msa.columns)
    assert found['antidiagonal_share'] == pytest.approx(len(LADDER) / msa.columns)
    state = removed[1]
    assert state['antidiagonal'].tolist() == [False, True]
    assert {tuple(pair) for pair in state['pairs'][state['stripe'] == 0]} == set(HELIX)
    assert {tuple(pair) for pair in state['pairs'][state['stripe'] == 1]} == set(LADDER)


def test_real_parameters_give_the_real_msa(msa, removed):
    assert same(inject(removed), msa)
    assert not same(removed[0], msa)
    _, first, other = check_any_msa(signal, msa)
    assert not same(first, other)


def test_only_the_order_inside_columns_changes(msa, removed):
    for edited in (removed[0], inject(removed, stripe_fraction=0.0), inject(removed, stripe_length=0.5)):
        assert np.array_equal(edited.residues[0], msa.residues[0]) and not edited.deletions[0].any()
        assert np.array_equal(cells(edited), cells(msa))


def test_every_combination_of_the_bounds_is_a_column_move(msa, removed):
    assert all(np.array_equal(cells(edited), cells(msa)) for edited in check_corners(signal, msa, removed))


def test_removing_takes_the_stripes_and_leaves_the_other_pairs(msa, removed):
    baseline = removed[0]
    assert by_chance(signal.recover(baseline)) and not by_chance(signal.recover(msa))
    assert information(baseline, HELIX + LADDER) < 0.03 * information(msa, HELIX + LADDER)
    assert information(baseline, LONE) > 0.9 * information(msa, LONE)


def test_stripe_fraction_and_orientation_choose_the_stripes(msa, removed):
    none = inject(removed, stripe_fraction=0.0)
    assert by_chance(signal.recover(none))
    assert information(none, LONE) > 0.9 * information(msa, LONE)
    only_ladder = inject(removed, orientation=1.0)
    assert all(coupled(only_ladder, msa, LADDER)) and not any(coupled(only_ladder, msa, HELIX))
    assert signal.recover(only_ladder)['diagonal_share'] <= 3 / 60 + 1e-9
    assert signal.recover(only_ladder)['antidiagonal_share'] == signal.recover(msa)['antidiagonal_share']
    only_helix = inject(removed, orientation=0.0)
    assert all(coupled(only_helix, msa, HELIX)) and not any(coupled(only_helix, msa, LADDER))
    assert signal.recover(only_helix)['antidiagonal_share'] <= 3 / 60 + 1e-9
    assert signal.recover(only_helix)['diagonal_share'] >= signal.recover(msa)['diagonal_share']
    # Three quarters of the diagonal stripes and three eighths of the antidiagonal ones: one and none.
    partly = inject(removed, stripe_fraction=0.75, orientation=0.25)
    assert coupled(partly, msa, [HELIX[0], LADDER[0]]) == [True, False]


def test_stripe_length_keeps_one_run_of_every_stripe(msa, removed):
    lengths = []
    for value in (0.25, 0.5, 0.75):
        edited = inject(removed, stripe_length=value)
        for stripe in (HELIX, LADDER):
            kept = np.flatnonzero(coupled(edited, msa, stripe))
            assert len(kept) == round(value * len(stripe))
            assert np.array_equal(kept, np.arange(kept[0], kept[-1] + 1))
        lengths.append(signal.recover(edited)['stripe_share'])
    assert lengths == sorted(lengths) and lengths[-1] < signal.recover(msa)['stripe_share']
    starts = {int(np.flatnonzero(coupled(inject(removed, seed, stripe_length=0.5), msa, HELIX))[0]) for seed in range(6)}
    assert len(starts) > 1


def test_an_msa_without_stripes_stays_as_it_is(small_msa):
    # The first 400 rows of ubiquitin have no stripe among their strongest pairs.
    baseline, first, other = check_any_msa(signal, small_msa)
    assert same(baseline, small_msa) and same(first, small_msa) and same(other, small_msa)


def test_recover_works_on_any_depth(msa, small_msa, real_msa):
    check_shallow(signal, msa)
    check_shallow(signal, small_msa)
    assert signal.recover(real_msa)['stripes'] >= 1
