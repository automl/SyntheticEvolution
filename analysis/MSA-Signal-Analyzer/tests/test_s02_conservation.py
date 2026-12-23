"""Signal 2, column conservation: what the edit keeps and what each parameter does."""
import numpy as np
import pytest

from conftest import load, synthetic_msa

edits = load('signals.edits')
conservation = load('signals.s02_conservation')
REAL = {name: spec['real'] for name, spec in conservation.PARAMETERS.items()}
SEQUENCE = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV'


@pytest.fixture(scope='module')
def context(small_msa):
    # Every third column counts as core.
    return dict(core=np.arange(small_msa.columns) % 3 == 0)


def rng(seed=0):
    return np.random.default_rng(seed)


def counts(msa):
    return conservation._counts(msa.residues[1:])


def inject(msa, context, seed=1, **changed):
    baseline, state = conservation.remove(msa, context, rng())
    return conservation.inject(baseline, state, {**REAL, **changed}, context, rng(seed))


def test_real_parameters_give_the_real_msa_back(small_msa, context):
    for msa, setting in ((small_msa, context), (small_msa, None), (synthetic_msa(SEQUENCE), None)):
        again = inject(msa, setting)
        assert np.array_equal(again.residues, msa.residues)
        assert np.array_equal(again.deletions, msa.deletions)


def test_every_point_inside_the_bounds_keeps_query_and_shape(small_msa, context):
    baseline, state = conservation.remove(small_msa, context, rng())
    bounds = [(spec['lower'], spec['upper']) for spec in conservation.PARAMETERS.values()]
    points = [[low for low, _ in bounds], [high for _, high in bounds]]
    points += [[rng(seed).uniform(low, high) for low, high in bounds] for seed in range(10)]
    for point in points:
        msa = conservation.inject(baseline, state, dict(zip(conservation.PARAMETERS, point)), context, rng())
        assert msa.residues.shape == small_msa.residues.shape
        assert msa.query == small_msa.query
        # Only amino acids change, and only into amino acids.
        assert np.array_equal(edits.INDEX[msa.residues] < 0, edits.INDEX[small_msa.residues] < 0)
        assert np.array_equal(msa.deletions, small_msa.deletions)
        assert all(np.isfinite(value) for value in conservation.recover(msa, context).values())


def test_removal_keeps_what_the_docstring_says(small_msa, context):
    baseline, state = conservation.remove(small_msa, context, rng())
    assert baseline.query == small_msa.query
    assert np.array_equal(baseline.deletions, small_msa.deletions)
    # Gaps and letters other than the 20 amino acids stay where they are.
    other = edits.INDEX[small_msa.residues] < 0
    assert np.array_equal(edits.INDEX[baseline.residues] < 0, other)
    assert np.array_equal(baseline.residues[other], small_msa.residues[other])
    assert np.array_equal(state['residues'], small_msa.residues)
    real, removed = counts(small_msa), counts(baseline)
    assert np.array_equal(removed.sum(axis=1), real.sum(axis=1))
    # A letter that was more frequent than another one is never less frequent afterwards.
    assert not ((real[:, :, None] > real[:, None, :]) & (removed[:, :, None] < removed[:, None, :])).any()
    # No cell is rewritten that the new counts do not need.
    changed = (baseline.residues != small_msa.residues).sum(axis=0)
    assert np.array_equal(changed, np.maximum(real - removed, 0).sum(axis=1))
    assert 0 < changed.sum() < 0.2 * small_msa.residues.size


def test_removal_puts_every_column_at_the_mean_entropy(real_msa):
    real = conservation.recover(real_msa)
    baseline, _ = conservation.remove(real_msa, None, rng())
    removed = conservation.recover(baseline)
    assert real['entropy_spread'] > 0.3
    assert removed['entropy_spread'] < 0.01
    assert removed['entropy'] == pytest.approx(real['entropy'], abs=0.01)


def test_the_scales_move_the_entropy_of_their_columns(small_msa, context):
    real = conservation.recover(small_msa, context)
    for scale, columns, others in (('entropy_scale', 'entropy_surface', 'entropy_core'),
                                   ('core_scale', 'entropy_core', 'entropy_surface')):
        measured = [conservation.recover(inject(small_msa, context, **{scale: value}), context)
                    for value in (0.0, 0.5, 1.0, 1.5, 2.0)]
        assert measured[0][columns] == 0
        assert measured[1][columns] == pytest.approx(0.5 * real[columns], rel=0.05)
        assert measured[2] == real
        assert measured[3][columns] == pytest.approx((real[columns] + conservation.MAXIMUM) / 2, rel=0.05)
        assert measured[4][columns] == pytest.approx(conservation.MAXIMUM, rel=0.01)
        # The other columns are the real ones.
        assert all(result[others] == real[others] for result in measured)
    # Without a core in the context the entropy scale is for every column.
    assert conservation.recover(inject(small_msa, None, entropy_scale=0.0))['entropy'] == 0


def test_contrast_moves_the_differences_between_the_columns(small_msa, context):
    real = conservation.recover(small_msa, context)
    spread = [conservation.recover(inject(small_msa, context, contrast=value), context)
              for value in (0.0, 0.5, 1.0, 1.5, 2.0)]
    assert spread[0]['entropy_spread'] < 0.1 * real['entropy_spread']
    assert spread[1]['entropy_spread'] == pytest.approx(0.5 * real['entropy_spread'], rel=0.1)
    assert spread[1]['entropy'] == pytest.approx(real['entropy'], rel=0.02)
    assert real['entropy_spread'] < spread[3]['entropy_spread'] < spread[4]['entropy_spread']
    # At 2 every column holds one letter or all 20 at equal shares.
    entropy = conservation._entropy(counts(inject(small_msa, context, contrast=2.0)))
    assert np.all((entropy < 0.01) | (entropy > conservation.MAXIMUM - 0.1))


def test_column_fraction_gives_that_share_of_the_columns_their_entropy_back(small_msa, context):
    baseline, state = conservation.remove(small_msa, context, rng())
    for share in (0.0, 0.25, 0.5):
        msa = conservation.inject(baseline, state, {**REAL, 'column_fraction': share}, context, rng(1))
        back = (msa.residues == small_msa.residues).all(axis=0)
        left = (msa.residues == baseline.residues).all(axis=0)
        assert np.all(back | left)
        assert (~left).sum() <= round(share * small_msa.columns)
        assert left.all() == (share == 0)
    spread = [conservation.recover(inject(small_msa, context, column_fraction=share))['entropy_spread']
              for share in (0.0, 0.5, 1.0)]
    assert spread[0] < spread[1] < spread[2]


def test_the_same_seed_gives_the_same_msa(small_msa, context):
    first, _ = conservation.remove(small_msa, context, rng(3))
    second, _ = conservation.remove(small_msa, context, rng(3))
    assert np.array_equal(first.residues, second.residues)
    changed = dict(entropy_scale=0.5, core_scale=1.5, contrast=0.5, column_fraction=0.5)
    assert np.array_equal(inject(small_msa, context, 5, **changed).residues,
                          inject(small_msa, context, 5, **changed).residues)
    assert not np.array_equal(inject(small_msa, context, 5, **changed).residues,
                              inject(small_msa, context, 6, **changed).residues)


def test_small_msas_give_numbers(small_msa, context):
    few = small_msa.subsample(8, rng())
    assert all(np.isfinite(value) for value in conservation.recover(few, context).values())
    assert np.array_equal(inject(few, context).residues, few.residues)
    lowest = {name: spec['lower'] for name, spec in conservation.PARAMETERS.items()}
    assert inject(few, context, **lowest).query == few.query
    alone = small_msa.subsample(1, rng())
    assert set(conservation.recover(alone, context).values()) == {0.0}
    assert np.array_equal(inject(alone, context, entropy_scale=2.0).residues, alone.residues)
