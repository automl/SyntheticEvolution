"""The signal spaces: what every signal must keep, and what each parameter does."""
import numpy as np
import pytest

from conftest import load

a3m = load('a3m')
signals = load('signals')
edits = load('signals.edits')
deletions = signals.SIGNALS['deletions']
class_tolerance = signals.SIGNALS['class_tolerance']


@pytest.fixture(scope='module')
def context(small_msa):
    # Every third column counts as core; helices and strands as DSSP finds them in ubiquitin (1UBQ).
    reduced = 'CEEEEEECCCCEEEEECCCCCCHHHHHHHHHHHHCCCCCCEEEEECCEECCCCCCCCCCCCCCCCEEEEEECCCCC'
    return dict(core=np.arange(small_msa.columns) % 3 == 0, reduced=np.array(list(reduced)))


def real_parameters(signal):
    return {name: spec['real'] for name, spec in signal.PARAMETERS.items()}


def rng(seed=0):
    return np.random.default_rng(seed)


def column_counts(msa):
    """Per column the sorted counts of its letters: what a relabeling cannot change."""
    return [sorted(np.unique(column, return_counts=True)[1]) for column in msa.residues[1:].T]


# ---- every signal -------------------------------------------------------------

@pytest.mark.parametrize('name', sorted(signals.SIGNALS))
def test_recover_gives_numbers_on_any_msa(name, small_msa, context):
    signal = signals.SIGNALS[name]
    for rows in (1, 2, 8, 40):
        numbers = signal.recover(a3m.Msa(small_msa.residues[:rows], small_msa.deletions[:rows]), context)
        assert numbers and all(np.isfinite(value) for value in numbers.values()), (rows, numbers)


@pytest.mark.parametrize('name', sorted(signals.SIGNALS))
def test_parameters_have_bounds_around_the_real_value(name):
    parameters = signals.SIGNALS[name].PARAMETERS
    assert 0 < len(parameters) <= 10
    for spec in parameters.values():
        assert spec['lower'] <= spec['real'] <= spec['upper']


@pytest.mark.parametrize('name', sorted(signals.SIGNALS))
def test_real_parameters_give_the_real_msa_back(name, small_msa, context):
    signal = signals.SIGNALS[name]
    baseline, state = signal.remove(small_msa, context, rng())
    again = signal.inject(baseline, state, real_parameters(signal), context, rng(1))
    assert np.array_equal(again.residues, small_msa.residues)
    assert np.array_equal(again.deletions, small_msa.deletions)


@pytest.mark.parametrize('name', sorted(signals.SIGNALS))
def test_query_row_and_shape_never_change(name, small_msa, context):
    signal = signals.SIGNALS[name]
    baseline, state = signal.remove(small_msa, context, rng())
    lowest = {key: spec['lower'] for key, spec in signal.PARAMETERS.items()}
    highest = {key: spec['upper'] for key, spec in signal.PARAMETERS.items()}
    for msa in (baseline, signal.inject(baseline, state, lowest, context, rng()),
                signal.inject(baseline, state, highest, context, rng())):
        assert msa.residues.shape == small_msa.residues.shape
        assert msa.query == small_msa.query
        assert np.array_equal(msa.deletions[0], small_msa.deletions[0])
        assert all(np.isfinite(value) or np.isnan(value) for value in signal.recover(msa, context).values())


@pytest.mark.parametrize('name', sorted(signals.SIGNALS))
def test_the_same_seed_gives_the_same_msa(name, small_msa, context):
    signal = signals.SIGNALS[name]
    baseline, state = signal.remove(small_msa, context, rng(3))
    again, _ = signal.remove(small_msa, context, rng(3))
    assert np.array_equal(baseline.residues, again.residues)
    quarter = {key: spec['lower'] + (spec['upper'] - spec['lower']) / 4 for key, spec in signal.PARAMETERS.items()}
    first = signal.inject(baseline, state, quarter, context, rng(5))
    second = signal.inject(baseline, state, quarter, context, rng(5))
    assert np.array_equal(first.residues, second.residues) and np.array_equal(first.deletions, second.deletions)


# ---- signal 5: deletions ------------------------------------------------------

def test_removing_deletions_touches_nothing_else(small_msa):
    baseline, _ = deletions.remove(small_msa, None, rng())
    assert np.array_equal(baseline.residues, small_msa.residues)
    assert not baseline.deletions.any()
    assert set(deletions.recover(baseline).values()) == {0.0}
    assert deletions.recover(small_msa)['mean_length'] > 0


def inject_deletions(msa, **changed):
    baseline, state = deletions.remove(msa, None, rng())
    return deletions.recover(deletions.inject(baseline, state, {**real_parameters(deletions), **changed}, None, rng(1)))


def test_deletion_parameters_move_what_they_name(real_msa):
    # The whole MSA: the first 400 rows hold only a dozen insertions.
    real = deletions.recover(real_msa)
    assert inject_deletions(real_msa, mean_scale=2.0)['mean_length'] == pytest.approx(2 * real['mean_length'])
    assert inject_deletions(real_msa, mean_scale=0.0)['mean_length'] == 0
    # Without variance the carriers of a column share its mean length; where they are stays.
    flat = inject_deletions(real_msa, variance_scale=0.0)
    assert flat['length_spread'] < 0.5 * real['length_spread']
    assert flat['mean_length'] == pytest.approx(real['mean_length'], rel=0.05)
    assert flat['row_fraction'] == pytest.approx(real['row_fraction'], rel=0.05)
    assert inject_deletions(real_msa, variance_scale=4.0)['length_spread'] > 1.3 * real['length_spread']
    half = inject_deletions(real_msa, position_fraction=0.5)
    assert half['position_fraction'] == pytest.approx(0.5 * real['position_fraction'], abs=0.02)
    assert inject_deletions(real_msa, row_fraction=0.0)['row_fraction'] == 0
    assert inject_deletions(real_msa, row_fraction=0.5)['row_fraction'] == pytest.approx(0.5 * real['row_fraction'], rel=0.25)


# ---- signal 3: class tolerance ------------------------------------------------

def test_relabeling_keeps_entropy_gaps_and_couplings(small_msa, context):
    baseline, state = class_tolerance.remove(small_msa, context, rng())
    assert not np.array_equal(baseline.residues, small_msa.residues)
    assert np.array_equal(baseline.deletions, small_msa.deletions)
    assert np.array_equal(baseline.residues == a3m.GAP, small_msa.residues == a3m.GAP)
    assert column_counts(baseline) == column_counts(small_msa)
    # Cells with the query's letter stay, in every column.
    same = small_msa.residues[1:] == small_msa.residues[0]
    assert np.array_equal(baseline.residues[1:] == baseline.residues[0], same)
    # The joint table of two columns keeps its counts: mutual information is unchanged.
    for i, j in ((3, 40), (10, 11)):
        joint = lambda msa: sorted(np.unique(msa.residues[1:, [i, j]], axis=0, return_counts=True)[1])
        assert joint(baseline) == joint(small_msa)
    assert sorted(state['permutation'][0]) == list(range(20))


def test_removing_class_tolerance_lowers_the_class_agreement(small_msa, context):
    real = class_tolerance.recover(small_msa, context)
    baseline, _ = class_tolerance.remove(small_msa, context, rng())
    removed = class_tolerance.recover(baseline, context)
    assert removed['same_class'] < 0.7 * real['same_class']
    for group in class_tolerance.GROUPS:
        assert removed[f'same_class_{group}'] < real[f'same_class_{group}']


def inject_classes(msa, context, **changed):
    baseline, state = class_tolerance.remove(msa, context, rng())
    parameters = {**real_parameters(class_tolerance), **changed}
    return class_tolerance.inject(baseline, state, parameters, context, rng(1))


def test_class_fidelity_keeps_classes_without_the_exact_letters(small_msa, context):
    real = class_tolerance.recover(small_msa, context)
    shuffled = inject_classes(small_msa, context, identity_fidelity=0.0)
    assert not np.array_equal(shuffled.residues, small_msa.residues)
    assert class_tolerance.recover(shuffled, context) == pytest.approx(real)
    assert column_counts(shuffled) == column_counts(small_msa)


def test_each_group_has_its_own_fidelity(small_msa, context):
    real = class_tolerance.recover(small_msa, context)
    baseline, _ = class_tolerance.remove(small_msa, context, rng())
    removed = class_tolerance.recover(baseline, context)
    halfway = {group: (real[f'same_class_{group}'] + removed[f'same_class_{group}']) / 2
               for group in ('hydrophobic', 'charge')}
    only = class_tolerance.recover(
        inject_classes(small_msa, context, charge_fidelity=0.0, other_fidelity=0.0), context)
    assert only['same_class_hydrophobic'] == pytest.approx(real['same_class_hydrophobic'])
    assert only['same_class_charge'] < halfway['charge']
    only = class_tolerance.recover(
        inject_classes(small_msa, context, hydrophobic_fidelity=0.0, other_fidelity=0.0), context)
    assert only['same_class_charge'] == pytest.approx(real['same_class_charge'])
    assert only['same_class_hydrophobic'] < halfway['hydrophobic']


def test_core_bias_puts_the_signal_into_core_or_surface_columns(small_msa, context):
    real = class_tolerance.recover(small_msa, context)
    core = class_tolerance.recover(inject_classes(small_msa, context, core_bias=1.0), context)
    assert core['same_class_core'] == pytest.approx(real['same_class_core'])
    assert core['same_class_surface'] < 0.8 * real['same_class_surface']
    surface = class_tolerance.recover(inject_classes(small_msa, context, core_bias=0.0), context)
    assert surface['same_class_surface'] == pytest.approx(real['same_class_surface'])
    assert surface['same_class_core'] < 0.8 * real['same_class_core']


def test_choose_picks_exact_shares():
    assert edits.choose(10, 0.3, rng()).sum() == 3
    group = np.arange(10) < 4
    chosen = edits.choose(10, 1.0, rng(), bias_to=group, bias=1.0)
    assert np.array_equal(chosen, group)
    assert edits.choose(10, 1.0, rng(), bias_to=group, bias=0.5).all()


# ---- joint spaces ---------------------------------------------------------------

def test_a_joint_space_removes_all_its_signals_and_puts_them_back(small_msa, context):
    joint = signals.Joint(dict(deletions=['mean_scale'], class_tolerance=['hydrophobic_fidelity', 'core_bias']))
    assert list(joint.PARAMETERS) == ['deletions__mean_scale', 'class_tolerance__hydrophobic_fidelity',
                                      'class_tolerance__core_bias']
    baseline, state = joint.remove(small_msa, context, rng())
    assert not baseline.deletions.any()
    assert class_tolerance.recover(baseline, context)['same_class'] < 0.6 * class_tolerance.recover(small_msa, context)['same_class']
    again = joint.inject(baseline, state, real_parameters(joint), context, rng(1))
    assert np.array_equal(again.residues, small_msa.residues) and np.array_equal(again.deletions, small_msa.deletions)
    # A parameter that is not free stays at its real value: only the deletions change here.
    other = joint.inject(baseline, state, dict(real_parameters(joint), deletions__mean_scale=0.0), context, rng(1))
    assert np.array_equal(other.residues, small_msa.residues) and not other.deletions.any()
    assert set(joint.recover(small_msa, context)) >= {'deletions__mean_length', 'class_tolerance__same_class'}
