"""Signal 7: the chemistry of coupled substitutions."""
import numpy as np
import pytest

from conftest import load
from test_s01_covariation import at, check_any_msa, check_corners, check_shallow, planted, rng, same

a3m = load('a3m')
coupling = load('signals.s00_coupling')
signal = load('signals.s07_pair_chemistry')

# The four letters of the two columns of a pair, for the bits 00, 01, 10, 11.
# The first bit of the first column is the second bit of the second column.
LETTERS = {
    'charge': ('KRDE', 'DKER'),         # a positive residue meets a negative one, and the reverse
    'size': ('LIGA', 'GLAI'),           # a large one meets a small one, and the reverse
    'aromatic': ('FWAS', 'YAFS'),       # two aromatic ones, or none
    'cysteine': ('CCST', 'CNCQ'),       # two cysteines, or none
}
PAIRS = {
    'charge': [(2, 30), (8, 40), (10, 33), (21, 52)],
    'size': [(12, 50), (15, 35), (0, 27), (23, 57)],
    'aromatic': [(28, 44), (25, 54), (6, 37), (18, 48)],
    'cysteine': [(5, 47), (17, 58), (13, 42), (31, 55)],
}
PLANTED = [pair for pairs in PAIRS.values() for pair in pairs]
ALPHABETS = {column: letters for name, pairs in PAIRS.items() for pair in pairs
             for column, letters in zip(pair, LETTERS[name])}


@pytest.fixture(scope='module')
def msa():
    # The query has a letter of no chemistry in the planted columns.
    return planted(PLANTED, alphabets=ALPHABETS, query={column: 'T' for column in ALPHABETS})


@pytest.fixture(scope='module')
def removed(msa):
    return signal.remove(msa, None, rng())


def recover(removed, seed=1, **changed):
    return signal.recover(signal.inject(*removed, at(signal, **changed), None, rng(seed)))


def counts(values):
    return sorted(np.unique(values, axis=0, return_counts=True)[1])


def test_the_planted_pairs_and_their_chemistry_are_found(msa, removed):
    pairs = removed[1]['pairs']
    assert {tuple(pair) for pair in pairs[:len(PLANTED)]} == set(PLANTED)
    assert len(np.unique(pairs)) == pairs.size       # every column in one pair only
    assert all(value > 0.02 for value in signal.recover(msa).values())


def test_real_parameters_give_the_real_msa_and_no_pair_the_baseline(msa, removed, small_msa):
    assert same(signal.inject(*removed, at(signal), None, rng(1)), msa)
    assert same(signal.inject(*removed, at(signal, pair_fraction=0.0), None, rng(1)), removed[0])
    _, first, other = check_any_msa(signal, small_msa)
    assert not same(first, other)


def test_renaming_keeps_the_information_and_the_profiles(msa, removed):
    quarter = {name: (spec['lower'] + spec['upper']) / 4 for name, spec in signal.PARAMETERS.items()}
    for edited in (removed[0], signal.inject(*removed, quarter, None, rng(2))):
        assert not same(edited, msa)
        assert np.array_equal(edited.residues[0], msa.residues[0])
        assert np.array_equal(edited.deletions, msa.deletions)
        assert np.array_equal(edited.residues == a3m.GAP, msa.residues == a3m.GAP)
        # A column keeps the counts of its letters and the cells that agree with the query.
        for column in range(msa.columns):
            assert counts(edited.residues[1:, column]) == counts(msa.residues[1:, column])
        assert np.array_equal(edited.residues[1:] == edited.residues[0], msa.residues[1:] == msa.residues[0])
        # The joint table of a pair keeps its counts, so the mutual information is the same.
        for pair in list(PLANTED) + [(2, 8), (30, 31)]:
            assert counts(edited.residues[1:, pair]) == counts(msa.residues[1:, pair])
        assert coupling.coupling_map(edited.residues[1:]) == pytest.approx(coupling.coupling_map(msa.residues[1:]), abs=1e-5)
    # Columns in no pair are not touched.
    free = np.setdiff1d(np.arange(msa.columns), removed[1]['pairs'])
    assert len(free) and np.array_equal(removed[0].residues[:, free], msa.residues[:, free])


def test_every_combination_of_the_bounds_is_a_renaming(msa, removed):
    for edited in check_corners(signal, msa, removed):
        assert np.array_equal(edited.deletions, msa.deletions)
        assert all(counts(edited.residues[1:, column]) == counts(msa.residues[1:, column]) for column in range(msa.columns))


def test_removing_leaves_the_chemistry_at_chance(msa, removed):
    real, gone = signal.recover(msa), signal.recover(removed[0])
    for name in signal.GROUPS:
        assert abs(gone[name]) < 0.35 * real[name]


@pytest.mark.parametrize('name', sorted(LETTERS))
def test_every_chemistry_has_its_own_fidelity(msa, removed, name):
    real = signal.recover(msa)
    none = {f'{other}_fidelity': 0.0 for other in signal.GROUPS}
    only = recover(removed, **{**none, f'{name}_fidelity': 1.0})
    without = recover(removed, **{f'{name}_fidelity': 0.0})
    assert only[name] == pytest.approx(real[name])
    # Lost alone, its letters are only mixed with N, Q, T and P: some stay by chance.
    assert abs(without[name]) < 0.6 * real[name]
    for other in set(signal.GROUPS) - {name}:
        assert abs(only[other]) < 0.5 * real[other]
        assert without[other] == pytest.approx(real[other])
    half = [recover(removed, seed, **{f'{name}_fidelity': 0.5})[name] for seed in range(4)]
    assert without[name] < np.mean(half) < real[name]


def test_pair_fraction_gives_the_strongest_pairs_their_chemistry_back(msa, removed):
    real = signal.recover(msa)
    found = [sum(recover(removed, pair_fraction=value).values()) for value in (0.0, 0.25, 0.5, 1.0)]
    assert found == sorted(found) and found[-1] == pytest.approx(sum(real.values()))
    assert found[1] > found[0] + 0.2 * (found[-1] - found[0])


def test_the_query_letters_of_a_pair_stay(removed):
    # A salt bridge in the query: K in column 2, D in column 30.
    msa = planted(PLANTED, alphabets=ALPHABETS)
    assert msa.query[2] == 'K' and msa.query[30] == 'D'
    baseline, state = signal.remove(msa, None, rng())
    assert same(signal.inject(baseline, state, at(signal), None, rng(1)), msa)
    pair = lambda edited: edited.residues[1:, [2, 30]].copy().view('S2').ravel()
    assert np.array_equal(pair(baseline) == b'KD', pair(msa) == b'KD')
    # The reversed pair becomes two equal letters or stays; other rows lose the opposite charges.
    reversed_ = pair(baseline)[pair(msa) == b'DK']
    assert len(set(reversed_)) == 1 and reversed_[0][:1] == reversed_[0][1:]
    assert signal.recover(baseline)['charge'] < 0.5 * signal.recover(msa)['charge']


def test_recover_works_on_any_depth(msa, small_msa):
    check_shallow(signal, msa)
    check_shallow(signal, small_msa)
