"""Signal 1 (pairwise covariation) and the coupling map it shares with signals 7 and 10."""
import itertools

import numpy as np
import pytest

from conftest import load

a3m = load('a3m')
coupling = load('signals.s00_coupling')
signal = load('signals.s01_covariation')

LETTERS = np.frombuffer(a3m.AMINO_ACIDS.encode(), dtype=np.uint8)
# Pairs (i, i + 4) as in a helix, an antiparallel ladder, and single pairs.
HELIX = [(column, column + 4) for column in range(5, 13)]
LADDER = [(22 + step, 45 - step) for step in range(7)]
LONE = [(1, 50), (3, 21), (48, 58), (52, 56), (19, 23), (46, 49)]
PLANTED = HELIX + LADDER + LONE


def planted(pairs, columns=60, rows=600, seed=0, alphabets=None, query=None):
    """An alignment with known couplings.

    Every column spells two hidden bits per row with four letters. A pair
    (i, j) shares one bit: the first bit of i is the second bit of j.
    ``alphabets`` gives columns their four letters (bits 00, 01, 10, 11),
    ``query`` gives columns their query letter.
    """
    rng = np.random.default_rng(seed)
    bits = rng.random((rows, columns, 2)) < 0.5
    for i, j in pairs:
        bits[:, j, 1] = bits[:, i, 0]
    alphabet = np.stack([rng.permutation(LETTERS)[:4] for _ in range(columns)])
    for column, letters in (alphabets or {}).items():
        alphabet[column] = np.frombuffer(letters.encode(), dtype=np.uint8)
    residues = alphabet[np.arange(columns), 2 * bits[:, :, 0] + bits[:, :, 1]]
    changed = rng.random(residues.shape) < 0.1
    residues[changed] = rng.choice(np.append(LETTERS, a3m.GAP), size=changed.sum())
    residues[0] = alphabet[:, 0]
    for column, letter in (query or {}).items():
        residues[0, column] = ord(letter)
    deletions = (rng.random(residues.shape) < 0.02) * rng.integers(1, 6, residues.shape)
    deletions[0] = 0
    return a3m.Msa(residues, deletions.astype(np.uint16))


def rng(seed=0):
    return np.random.default_rng(seed)


def at(module, **changed):
    """The real parameters of a signal, with some changed."""
    return {**{name: spec['real'] for name, spec in module.PARAMETERS.items()}, **changed}


def bound(module, side):
    return {name: spec[side] for name, spec in module.PARAMETERS.items()}


def cells(msa):
    """Per column its cells (residue with deletion count), sorted: what a column move cannot change."""
    return np.sort(msa.residues[1:].astype(int) * 2 ** 16 + msa.deletions[1:], axis=0)


def same(first, second):
    return np.array_equal(first.residues, second.residues) and np.array_equal(first.deletions, second.deletions)


def check_any_msa(module, msa):
    """What every signal must do on one MSA, as the tests of ``test_signals`` ask it."""
    baseline, state = module.remove(msa, None, rng(3))
    assert same(baseline, module.remove(msa, None, rng(3))[0])
    assert same(module.inject(baseline, state, at(module), None, rng(1)), msa)
    for edited in (baseline, module.inject(baseline, state, bound(module, 'lower'), None, rng()),
                   module.inject(baseline, state, bound(module, 'upper'), None, rng())):
        assert edited.residues.shape == msa.residues.shape
        assert edited.query == msa.query and not edited.deletions[0].any()
        assert all(np.isfinite(value) for value in module.recover(edited).values())
    quarter = {name: (spec['lower'] + spec['upper']) / 4 for name, spec in module.PARAMETERS.items()}
    first = module.inject(baseline, state, quarter, None, rng(5))
    assert same(first, module.inject(baseline, state, quarter, None, rng(5)))
    return baseline, first, module.inject(baseline, state, quarter, None, rng(6))


def check_corners(module, msa, removed):
    """``inject`` takes every combination of the bounds; returns the MSAs."""
    names = list(module.PARAMETERS)
    edited = []
    for corner in itertools.product(('lower', 'upper'), repeat=len(names)):
        parameters = {name: module.PARAMETERS[name][side] for name, side in zip(names, corner)}
        edited.append(module.inject(*removed, parameters, None, rng(len(edited))))
        assert edited[-1].residues.shape == msa.residues.shape
        assert edited[-1].query == msa.query and not edited[-1].deletions[0].any()
    return edited


def check_shallow(module, msa):
    """``recover`` gives numbers on a few rows and on the query alone."""
    for rows in (8, 3, 2, 1):
        values = module.recover(msa.subsample(rows, rng()))
        assert all(isinstance(value, float) and np.isfinite(value) for value in values.values())
    assert set(module.recover(msa.subsample(1, rng())).values()) == {0.0}


@pytest.fixture(scope='module')
def msa():
    return planted(PLANTED)


@pytest.fixture(scope='module')
def removed(msa):
    return signal.remove(msa, None, rng())


def inject(removed, seed=1, **changed):
    return signal.inject(*removed, at(signal, **changed), None, rng(seed))


def information(msa, pairs):
    """Mean coupling of some pairs."""
    pairs = np.array(pairs)
    return coupling.coupling_map(msa.residues[1:])[pairs[:, 0], pairs[:, 1]].mean()


# ---- the coupling map ---------------------------------------------------------

def test_coupling_map_is_mutual_information_with_the_average_product_correction():
    residues = rng().choice(np.append(LETTERS[:5], a3m.GAP), size=(200, 6))
    residues[:, 4] = np.where(rng(1).random(200) < 0.7, residues[:, 1], residues[:, 4])
    raw = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            both = (residues[:, i] != a3m.GAP) & (residues[:, j] != a3m.GAP)
            first, second = residues[both, i], residues[both, j]
            for a in np.unique(first):
                for b in np.unique(second):
                    joint = ((first == a) & (second == b)).mean()
                    if joint and i != j:
                        raw[i, j] += both.mean() * joint * np.log(joint / ((first == a).mean() * (second == b).mean()))
    mean = raw.sum(axis=0) / 5
    expected = raw - np.outer(mean, mean) / mean.mean()
    np.fill_diagonal(expected, 0)
    found = coupling.coupling_map(residues)
    assert found == pytest.approx(expected, abs=1e-5)
    assert tuple(coupling.strongest_pairs(found, 1)[0]) == (1, 4)


def test_coupling_map_finds_the_planted_pairs(msa):
    found = coupling.strongest_pairs(coupling.coupling_map(msa.residues[coupling.sample(msa)]), len(PLANTED))
    assert {tuple(pair) for pair in found} == set(PLANTED)
    assert np.array_equal(coupling.sample(msa, 100), coupling.sample(msa, 100))
    assert len(coupling.sample(msa, 100)) == 100 and 0 not in coupling.sample(msa, 100)


def test_mosaic_keeps_pairs_apart_and_together():
    together = np.array([(0, 1), (1, 2), (3, 4), (5, 6)])
    apart = np.array([(2, 3), (0, 5)])
    colour = coupling.mosaic(8, together, apart, rng())
    assert colour[2] != colour[3] and colour[0] != colour[5]
    assert colour[0] == colour[1] == colour[2] and colour[3] == colour[4] and colour[5] == colour[6]
    assert not coupling.mosaic(8, together, apart[:0], rng()).any()
    source = coupling.sources(100, 8, together, apart, rng())
    assert np.array_equal(np.sort(source, axis=0), np.repeat(np.arange(100)[:, None], 8, axis=1))
    assert np.array_equal(source[:, 0], source[:, 2]) and not np.array_equal(source[:, 2], source[:, 3])


# ---- signal 1 -----------------------------------------------------------------

def test_real_parameters_give_the_real_msa_and_the_lowest_the_baseline(msa, removed, small_msa):
    assert same(inject(removed), msa)
    assert same(signal.inject(*removed, bound(signal, 'lower'), None, rng(1)), removed[0])
    assert not same(removed[0], msa)
    _, first, other = check_any_msa(signal, small_msa)
    assert not same(first, other)


def test_only_the_order_inside_columns_changes(msa, removed):
    quarter = {name: (spec['lower'] + spec['upper']) / 4 for name, spec in signal.PARAMETERS.items()}
    for edited in (removed[0], signal.inject(*removed, quarter, None, rng(2)), inject(removed, range_balance=0.0)):
        assert np.array_equal(edited.residues[0], msa.residues[0]) and not edited.deletions[0].any()
        assert np.array_equal(cells(edited), cells(msa))


def test_every_combination_of_the_bounds_is_a_column_move(msa, removed):
    assert all(np.array_equal(cells(edited), cells(msa)) for edited in check_corners(signal, msa, removed))


def test_removing_leaves_no_coupling(msa, removed):
    real, gone = signal.recover(msa), signal.recover(removed[0])
    assert real['strength'] > 0.1 and real['reproducible'] > 0.3
    for key in ('strength', 'strength_long', 'strength_short'):
        assert abs(gone[key]) < 0.03 * real['strength']
    assert gone['reproducible'] < 0.1
    assert information(removed[0], PLANTED) < 0.03 * information(msa, PLANTED)
    # The planted pairs are the strongest the removal found.
    assert {tuple(pair) for pair in removed[1]['pairs'][:len(PLANTED)]} == set(PLANTED)


def test_strength_and_penetrance_scale_the_coupling(msa, removed):
    real = signal.recover(msa)['strength']
    for name in ('strength', 'row_penetrance'):
        found = [signal.recover(inject(removed, **{name: value}))['strength'] for value in (0.0, 0.5, 0.75, 1.0)]
        assert found == sorted(found) and found[-1] == real
        assert abs(found[0]) < 0.03 * real and 0.05 * real < found[1] < 0.6 * real < found[3]
    # Penetrance leaves whole rows without couplings, strength single cells.
    carried = (inject(removed, row_penetrance=0.5).residues == msa.residues).all(axis=1)
    assert carried.mean() == pytest.approx(0.5, abs=0.01)
    assert (inject(removed, strength=0.5).residues == msa.residues).all(axis=1).mean() < 0.01
    # The coupling follows strength about linearly, penetrance about with its square.
    half = [signal.recover(inject(removed, **{name: 0.5}))['strength'] / real for name in ('strength', 'row_penetrance')]
    assert 0.3 < half[0] < 0.6 and 0.1 < half[1] < 0.3


def test_pair_fraction_keeps_the_strongest_pairs(msa, removed):
    pairs = removed[1]['pairs']
    kept, dropped = pairs[:10], pairs[10:len(PLANTED)]
    edited = inject(removed, pair_fraction=10 / len(pairs))
    assert information(edited, kept) > 0.7 * information(msa, kept)
    assert information(edited, dropped) < 0.05 * information(msa, dropped)
    found = [signal.recover(inject(removed, pair_fraction=value))['strength'] for value in (0.0, 0.1, 0.2, 1.0)]
    assert found == sorted(found) and found[1] > 0.1 * found[3]


def test_range_balance_chooses_between_close_and_distant_pairs(msa, removed):
    distant = [pair for pair in PLANTED if pair[1] - pair[0] >= coupling.LONG]
    close = [pair for pair in PLANTED if pair[1] - pair[0] < coupling.LONG]
    real = signal.recover(msa)
    only_close, only_distant = inject(removed, range_balance=0.0), inject(removed, range_balance=1.0)
    assert information(only_close, close) > 0.8 * information(msa, close)
    assert information(only_close, distant) < 0.05 * information(msa, distant)
    assert information(only_distant, distant) > 0.8 * information(msa, distant)
    assert information(only_distant, close) < 0.05 * information(msa, close)
    assert signal.recover(only_close)['strength_long'] < 0.1 * real['strength_long']
    assert signal.recover(only_close)['strength_short'] > 0.8 * real['strength_short']
    assert signal.recover(only_distant)['strength_short'] < 0.1 * real['strength_short']
    assert signal.recover(only_distant)['strength_long'] > 0.8 * real['strength_long']


def test_strength_spread_weakens_the_strongest_pairs(msa, removed):
    found = [signal.recover(inject(removed, strength_spread=value))['spread'] for value in (0.0, 0.5, 1.0)]
    assert found == sorted(found) and found[0] < 0.5 * found[2]
    # The pairs below the median kept pair are not touched.
    weak = removed[1]['pairs'][-5:]
    assert information(inject(removed, strength_spread=0.0), weak) == pytest.approx(information(msa, weak), abs=0.02)


def test_recover_works_on_any_depth(msa, small_msa):
    check_shallow(signal, msa)
    check_shallow(signal, small_msa)
