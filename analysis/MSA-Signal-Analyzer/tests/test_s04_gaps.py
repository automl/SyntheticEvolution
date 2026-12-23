"""Signal 4, gaps: what the edit keeps and what each parameter does."""
import numpy as np
import pytest

from conftest import load, synthetic_msa

a3m = load('a3m')
edits = load('signals.edits')
gaps = load('signals.s04_gaps')
REAL = {name: spec['real'] for name, spec in gaps.PARAMETERS.items()}
SEQUENCE = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV'
LOOP = slice(30, 40)


def rng(seed=0):
    return np.random.default_rng(seed)


def is_gap(msa):
    return msa.residues == a3m.GAP


def inject(msa, context=None, seed=1, **changed):
    baseline, state = gaps.remove(msa, context, rng())
    return gaps.inject(baseline, state, {**REAL, **changed}, context, rng(seed))


def measure(msa, context=None, **changed):
    return gaps.recover(inject(msa, context, **changed), context)


@pytest.fixture(scope='module')
def loop_msa():
    """Mutated copies of a sequence with a terminal run of gaps and a run inside the loop columns."""
    generator = rng(7)
    query = np.frombuffer(SEQUENCE.encode(), dtype=np.uint8)
    residues = np.tile(query, (300, 1))
    mutated = generator.random(residues.shape) < 0.3
    residues[mutated] = generator.choice(edits.LETTERS, size=mutated.sum())
    deletions = ((generator.random(residues.shape) < 0.05) * 2).astype(np.uint16)
    for row in residues:
        row[:generator.integers(0, 12)] = a3m.GAP
        begin = generator.integers(LOOP.start, LOOP.stop - 4)
        row[begin:begin + generator.integers(1, 5)] = a3m.GAP
    residues[0] = query
    deletions[0] = 0
    deletions[residues == a3m.GAP] = 0
    reduced = np.full(len(SEQUENCE), 'H')
    reduced[LOOP] = 'C'
    return a3m.Msa(residues, deletions), dict(reduced=reduced)


def test_real_parameters_give_the_real_msa_back(small_msa, real_msa, loop_msa):
    for msa in (small_msa, real_msa, loop_msa[0], synthetic_msa(SEQUENCE)):
        again = inject(msa)
        assert np.array_equal(again.residues, msa.residues)
        assert np.array_equal(again.deletions, msa.deletions)


def test_removal_fills_the_gaps_and_keeps_everything_else(small_msa):
    baseline, state = gaps.remove(small_msa, None, rng())
    real = is_gap(small_msa)
    assert real[1:].any() and not is_gap(baseline).any()
    assert np.array_equal(baseline.residues[~real], small_msa.residues[~real])
    assert np.array_equal(baseline.deletions, small_msa.deletions)
    assert np.array_equal(state['gaps'], real)
    assert set(gaps.recover(baseline).values()) == {0.0}
    assert gaps.recover(small_msa)['gap_fraction'] > 0.05
    # Every filled cell holds a letter that a row of the real MSA has in that column.
    for column in range(small_msa.columns):
        known = set(small_msa.residues[1:, column][~real[1:, column]])
        assert set(baseline.residues[real[:, column], column]) <= known


def test_a_column_without_residues_gets_the_letter_of_the_query(small_msa):
    msa = small_msa.copy()
    msa.residues[1:, 5] = a3m.GAP
    baseline, _ = gaps.remove(msa, None, rng())
    assert np.all(baseline.residues[:, 5] == msa.residues[0, 5])


def test_every_point_inside_the_bounds_keeps_what_the_docstring_says(loop_msa):
    msa, context = loop_msa
    baseline, state = gaps.remove(msa, context, rng())
    bounds = [(spec['lower'], spec['upper']) for spec in gaps.PARAMETERS.values()]
    points = [[low for low, _ in bounds], [high for _, high in bounds]]
    points += [[rng(seed).uniform(low, high) for low, high in bounds] for seed in range(20)]
    lost = 0
    for point in points:
        result = gaps.inject(baseline, state, dict(zip(gaps.PARAMETERS, point)), context, rng())
        assert result.residues.shape == msa.residues.shape
        assert result.query == msa.query
        # A cell is a gap or holds the letter of the baseline, which is the real one where there was one.
        new = is_gap(result)
        assert np.array_equal(result.residues[~new], baseline.residues[~new])
        # A residue that becomes a gap loses its deletion count; all other counts stay.
        became = new & ~is_gap(msa)
        assert np.array_equal(result.deletions, np.where(became, 0, msa.deletions))
        lost += msa.deletions[became].sum()
        assert all(np.isfinite(value) for value in gaps.recover(result, context).values())
    assert lost > 0


def test_gap_scale_multiplies_the_gaps_of_every_column(real_msa):
    real = gaps.recover(real_msa)
    assert np.array_equal(inject(real_msa, gap_scale=0.0).residues, gaps.remove(real_msa, None, rng())[0].residues)
    half = inject(real_msa, gap_scale=0.5)
    # Fewer gaps are a part of the real gaps.
    assert not (is_gap(half) & ~is_gap(real_msa)).any()
    assert np.allclose(is_gap(half).mean(axis=0), 0.5 * is_gap(real_msa).mean(axis=0), atol=0.02)
    double = gaps.recover(inject(real_msa, gap_scale=2.0))
    most = gaps.recover(inject(real_msa, gap_scale=4.0))
    assert 1.5 * real['gap_fraction'] < double['gap_fraction'] <= 2 * real['gap_fraction']
    assert double['gap_fraction'] < most['gap_fraction'] <= 4 * real['gap_fraction']


def test_run_length_changes_the_runs_at_the_same_number_of_gaps(real_msa):
    real = gaps.recover(real_msa)
    single = inject(real_msa, run_length=0.0)
    assert gaps.recover(single)['run_length'] < 1.5
    # The pieces of a run stay on its columns.
    assert np.allclose(is_gap(single).mean(axis=0), is_gap(real_msa).mean(axis=0), atol=0.02)
    lengths = [measure(real_msa, run_length=value) for value in (0.0, 0.5, 1.0, 2.0, 4.0)]
    assert all(short['run_length'] < long['run_length'] for short, long in zip(lengths, lengths[1:]))
    assert lengths[1]['run_length'] == pytest.approx(0.5 * real['run_length'], rel=0.2)
    assert lengths[3]['run_length'] > 1.5 * real['run_length']
    assert all(result['gap_fraction'] == pytest.approx(real['gap_fraction'], rel=0.03) for result in lengths)


def test_end_bias_sets_the_share_of_the_terminal_gaps(small_msa):
    real = gaps.recover(small_msa)
    assert 0.5 < real['terminal_share'] < 1
    assert measure(small_msa, end_bias=0.0)['terminal_share'] == 0
    assert measure(small_msa, end_bias=0.25)['terminal_share'] == pytest.approx(0.5 * real['terminal_share'], abs=0.1)
    assert measure(small_msa, end_bias=0.75)['terminal_share'] > real['terminal_share']
    only = measure(small_msa, end_bias=1.0)
    assert only['terminal_share'] == 1
    assert only['gap_fraction'] == pytest.approx(real['gap_fraction'], rel=0.05)


def test_row_concentration_moves_the_differences_between_the_rows(small_msa):
    real = is_gap(small_msa)[1:].sum(axis=1)
    measured = [measure(small_msa, row_concentration=value) for value in (0.0, 0.5, 1.0, 1.5, 2.0)]
    assert all(low['row_concentration'] < high['row_concentration'] for low, high in zip(measured, measured[1:]))
    assert all(result['gap_fraction'] == pytest.approx(measured[2]['gap_fraction'], rel=0.05) for result in measured)
    # At 0 the rows with gaps all have about the mean number of gaps.
    even = is_gap(inject(small_msa, row_concentration=0.0))[1:].sum(axis=1)
    assert np.median(np.abs(even[real > 0] - real[real > 0].mean())) <= 1
    # At 2 they have none or are nearly empty.
    packed = is_gap(inject(small_msa, row_concentration=2.0))[1:].sum(axis=1)
    assert np.mean((packed == 0) | (packed > 0.9 * small_msa.columns)) > 0.95


def test_loop_alignment_keeps_the_internal_runs_on_their_columns(loop_msa):
    msa, context = loop_msa
    real = gaps.recover(msa, context)
    assert real['internal_loop_share'] == 1
    loose = inject(msa, context, loop_alignment=0.0)
    measured = gaps.recover(loose, context)
    assert measured['internal_loop_share'] < 0.4
    assert measured['column_concentration'] < 0.5 * real['column_concentration']
    assert measured['gap_fraction'] == pytest.approx(real['gap_fraction'], rel=0.05)
    # The terminal runs stay.
    assert np.all(is_gap(loose)[:, :12] | ~is_gap(msa)[:, :12])
    half = gaps.recover(inject(msa, context, loop_alignment=0.5), context)
    assert measured['internal_loop_share'] < half['internal_loop_share'] < 1


def test_the_same_seed_gives_the_same_msa(small_msa):
    first, _ = gaps.remove(small_msa, None, rng(3))
    second, _ = gaps.remove(small_msa, None, rng(3))
    other, _ = gaps.remove(small_msa, None, rng(4))
    assert np.array_equal(first.residues, second.residues)
    assert not np.array_equal(first.residues, other.residues)
    changed = dict(gap_scale=1.5, run_length=0.5, end_bias=0.4, row_concentration=0.7, loop_alignment=0.5)
    assert np.array_equal(inject(small_msa, seed=5, **changed).residues, inject(small_msa, seed=5, **changed).residues)
    assert not np.array_equal(inject(small_msa, seed=5, **changed).residues,
                              inject(small_msa, seed=6, **changed).residues)


def test_small_msas_give_numbers(small_msa, loop_msa):
    context = loop_msa[1]
    few = loop_msa[0].subsample(8, rng())
    assert all(np.isfinite(value) for value in gaps.recover(few, context).values())
    assert np.array_equal(inject(few, context).residues, few.residues)
    highest = {name: spec['upper'] for name, spec in gaps.PARAMETERS.items()}
    assert inject(few, context, **highest).query == few.query
    alone = small_msa.subsample(1, rng())
    assert set(gaps.recover(alone).values()) == {0.0}
    assert np.array_equal(inject(alone, gap_scale=4.0).residues, alone.residues)
    # No gaps at all: nothing to put back.
    full = gaps.remove(small_msa, None, rng())[0]
    assert np.array_equal(inject(full, gap_scale=4.0).residues, full.residues)
