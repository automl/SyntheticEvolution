"""Signal 6: hydrophobic periodicity of the substitutions."""
import numpy as np
import pytest

from conftest import load

a3m = load('a3m')
periodicity = load('signals.s06_periodicity')

REAL = {name: spec['real'] for name, spec in periodicity.PARAMETERS.items()}
# Helix, strand and coil of the crystal structure of ubiquitin (1UBQ), as the analyzer reduces DSSP.
CONTEXT = dict(reduced=np.array(list(
    'CEEEEEECCCCEEEEECCCCCCHHHHHHHHHHHHCCCCCCEEEEECCEECCCCCCCCCCCCCCCCEEEEEECCCCC')))
ELEMENTS = [('E', 1, 7), ('E', 11, 16), ('H', 22, 34), ('E', 40, 45), ('E', 65, 71)]


def rng(seed=0):
    return np.random.default_rng(seed)


def inject(msa, seed=1, **changed):
    baseline, state = periodicity.remove(msa, CONTEXT, rng())
    return periodicity.inject(baseline, state, {**REAL, **changed}, CONTEXT, rng(seed))


def recovered(msa, **changed):
    return periodicity.recover(inject(msa, **changed), CONTEXT)


def test_elements_are_the_helices_and_strands_of_four_or_more_residues():
    assert periodicity._elements(CONTEXT['reduced']) == ELEMENTS    # the strand of two residues is left out


def test_recover_measures_a_planted_wave():
    # 300 rows that differ from an all-Ala query in every cell: Leu on one face of the helix, Lys on the other.
    reduced = np.array(list('CCC' + 'H' * 18 + 'CCC'))
    face = np.cos(2 * np.pi * np.arange(24) / 3.6) > 0
    residues = np.tile(np.where(face, ord('L'), ord('K')).astype(np.uint8), (301, 1))
    residues[0] = ord('A')
    msa = a3m.Msa(residues, np.zeros(residues.shape, dtype=np.uint16))
    result = periodicity.recover(msa, dict(reduced=reduced))
    assert result['helix_period'] == pytest.approx(3.6)
    assert result['helix_moment'] > 0.6
    assert result['helix_aligned'] == pytest.approx(0, abs=1e-9)     # the query has no wave of its own
    assert (result['strand_moment'], result['strand_period']) == (0, 0)
    # A wave half a period further gives the same moment.
    shifted = a3m.Msa(np.where(residues == ord('A'), residues, residues ^ ord('L') ^ ord('K')), msa.deletions)
    assert periodicity.recover(shifted, dict(reduced=reduced))['helix_moment'] == pytest.approx(result['helix_moment'])


def test_real_parameters_give_the_real_msa_back(small_msa, real_msa):
    for msa in (small_msa, real_msa):
        again = inject(msa)
        assert np.array_equal(again.residues, msa.residues)
        assert np.array_equal(again.deletions, msa.deletions)


def test_query_row_and_shape_never_change(small_msa):
    baseline, _ = periodicity.remove(small_msa, CONTEXT, rng())
    lowest = {name: spec['lower'] for name, spec in periodicity.PARAMETERS.items()}
    highest = {name: spec['upper'] for name, spec in periodicity.PARAMETERS.items()}
    for msa in (baseline, inject(small_msa, **lowest), inject(small_msa, **highest)):
        assert msa.residues.shape == small_msa.residues.shape
        assert np.array_equal(msa.residues[0], small_msa.residues[0])
        assert np.array_equal(msa.deletions, small_msa.deletions)
        assert all(np.isfinite(value) for value in periodicity.recover(msa, CONTEXT).values())


def test_removal_is_a_relabeling_that_spares_the_query_letter_gly_and_pro(real_msa):
    baseline, state = periodicity.remove(real_msa, CONTEXT, rng())
    assert np.array_equal(baseline.deletions, real_msa.deletions)
    assert np.array_equal(baseline.residues == a3m.GAP, real_msa.residues == a3m.GAP)
    counts = lambda msa: [sorted(np.unique(column, return_counts=True)[1]) for column in msa.residues[1:].T]
    assert counts(baseline) == counts(real_msa)
    # The joint table of two columns keeps its counts: mutual information is unchanged.
    for pair in ([3, 26], [12, 13], [27, 68]):
        joint = lambda msa: sorted(np.unique(msa.residues[1:, pair], axis=0, return_counts=True)[1])
        assert joint(baseline) == joint(real_msa)
    for kept in (real_msa.residues[0], ord('G'), ord('P')):
        assert np.array_equal(baseline.residues == kept, real_msa.residues == kept)
    # Two rows differ in the same columns as before, the query included.
    differ = lambda msa: msa.residues[:40, None] != msa.residues[None, :40]
    assert np.array_equal(differ(baseline), differ(real_msa))
    # Only columns of helices and strands change, and at most three pairs of letters in each.
    changed = np.flatnonzero((baseline.residues != real_msa.residues).any(axis=0))
    inside = np.concatenate([np.arange(start, end) for _, start, end in ELEMENTS])
    assert len(changed) > 20 and set(changed) <= set(inside)
    assert ((state['permutation'] != np.arange(20)).sum(axis=1) <= 2 * periodicity.EXCHANGES).all()
    assert all(sorted(table) == list(range(20)) for table in state['permutation'])


def test_removal_flattens_the_wave(real_msa, small_msa):
    for msa in (real_msa, small_msa):
        real = periodicity.recover(msa, CONTEXT)
        removed = periodicity.recover(periodicity.remove(msa, CONTEXT, rng())[0], CONTEXT)
        for name in ('helix_moment', 'strand_moment', 'helix_aligned', 'strand_aligned'):
            assert real[name] > 0 and abs(removed[name]) < 0.2 * real[name]


def test_amplitude_scales_the_moment(real_msa):
    real = periodicity.recover(real_msa, CONTEXT)
    removed = recovered(real_msa, amplitude=0.0)
    assert removed == periodicity.recover(periodicity.remove(real_msa, CONTEXT, rng())[0], CONTEXT)
    half, double, triple = (recovered(real_msa, amplitude=value) for value in (0.5, 2.0, 3.0))
    for name in ('helix_moment', 'strand_moment'):
        assert half[name] == pytest.approx(0.5 * real[name], rel=0.1)
        assert removed[name] < half[name] < real[name] < 1.3 * real[name] < double[name] < triple[name]


def test_phase_moves_the_wave_against_the_query(real_msa):
    real = periodicity.recover(real_msa, CONTEXT)
    quarter, opposite = recovered(real_msa, phase=0.25), recovered(real_msa, phase=0.5)
    assert real['helix_aligned'] > quarter['helix_aligned'] > 0 > opposite['helix_aligned']
    assert quarter['helix_moment'] > 0.6 * real['helix_moment']
    # A wave of period 2 has only two phases: half a period turns it over, a quarter makes it vanish.
    assert opposite['strand_aligned'] < -0.5 * real['strand_aligned']
    assert quarter['strand_moment'] < 0.2 * real['strand_moment']


def test_the_periods_write_another_wave(real_msa):
    real = periodicity.recover(real_msa, CONTEXT)
    for period in (2.0, 2.5, 4.5):
        result = recovered(real_msa, helix_period=period)
        assert result['helix_period'] == pytest.approx(period, abs=0.15)
        assert result['helix_moment'] < 0.5 * real['helix_moment']       # at 3.6 little is left
        assert {name: result[name] for name in result if 'strand' in name} == \
            {name: real[name] for name in real if 'strand' in name}
    result = recovered(real_msa, strand_period=4.5)
    assert result['strand_moment'] < 0.5 * real['strand_moment']
    assert result['strand_period'] > 4
    assert result['helix_moment'] == real['helix_moment']


def test_element_fraction_is_the_share_of_elements_with_a_wave(real_msa):
    baseline, state = periodicity.remove(real_msa, CONTEXT, rng())
    for share, expected in ((0.0, 0), (0.4, 2), (0.8, 4), (1.0, 5)):
        injected = periodicity.inject(baseline, state, {**REAL, 'element_fraction': share}, CONTEXT, rng(1))
        # Every element is either as in the real MSA or as in the baseline.
        as_real = [np.array_equal(injected.residues[:, start:end], real_msa.residues[:, start:end])
                   for _, start, end in ELEMENTS]
        as_baseline = [np.array_equal(injected.residues[:, start:end], baseline.residues[:, start:end])
                       for _, start, end in ELEMENTS]
        assert sum(as_real) == expected and sum(as_baseline) == len(ELEMENTS) - expected


def test_the_same_seed_gives_the_same_msa(real_msa):
    half = dict(amplitude=0.5, helix_period=3.0, strand_period=3.0, phase=0.3, element_fraction=0.5)
    first, second = inject(real_msa, seed=5, **half), inject(real_msa, seed=5, **half)
    assert np.array_equal(first.residues, second.residues)
    assert any(not np.array_equal(first.residues, inject(real_msa, seed=seed, **half).residues) for seed in (6, 7, 8))


def test_recover_works_on_a_few_rows_and_on_the_query_alone(small_msa):
    few = periodicity.recover(small_msa.subsample(8, rng()), CONTEXT)
    assert all(np.isfinite(value) for value in few.values())
    alone = periodicity.recover(a3m.Msa(small_msa.residues[:1], small_msa.deletions[:1]), CONTEXT)
    assert set(alone.values()) == {0.0}
    # Without helices and strands there is nothing to measure or to change.
    coil = dict(reduced=np.full(small_msa.columns, 'C'))
    assert set(periodicity.recover(small_msa, coil).values()) == {0.0}
    baseline, state = periodicity.remove(small_msa, coil, rng())
    assert np.array_equal(baseline.residues, small_msa.residues)
    assert np.array_equal(periodicity.inject(baseline, state, REAL, coil, rng()).residues, small_msa.residues)
