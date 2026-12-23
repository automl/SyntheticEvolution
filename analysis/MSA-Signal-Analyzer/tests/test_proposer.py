"""The sampling rule on made-up responses: no AF3 and no NePS needed."""
import numpy as np
import pytest

from conftest import load

proposer = load('proposer')
NAMES = load('features.categories').NAMES
SETTINGS = dict(initial_per_parameter=4, refit_every=10, fold_tm=0.5, seed=7)
DIMENSIONS = 3


def response(x):
    """A made-up protein: the fold is lost beyond x0 = 0.6; 'loops' depends on x1, 'termini' on x2."""
    mean = {name: 0.0 for name in NAMES}
    mean['loops'] = 8 * np.sin(3 * x[1])
    mean['termini'] = 8 * x[2] ** 2
    mean['ensemble'] = None                         # e.g. predictions without samples
    return dict(x=np.asarray(x), tm=float(0.95 - 0.75 * x[0]), mean=mean,
                spread={name: 0.5 for name in NAMES}, runs=3)


def simulate(count, settings=SETTINGS):
    finished, slots, cache = [], [], {}
    for _ in range(count):
        x, slot, cache = proposer.propose(DIMENSIONS, finished, [], settings, cache)
        finished.append(response(x))
        slots.append(slot)
    return finished, slots, cache


@pytest.fixture(scope='module')
def history():
    return simulate(60)


def test_space_maps_to_the_unit_cube_and_back():
    space = proposer.Space(dict(scale=dict(lower=0.0, upper=10.0), rows=dict(lower=8, upper=8000, log=True)))
    assert space.to_unit(dict(scale=2.5, rows=8)) == pytest.approx([0.25, 0.0])
    assert space.to_unit(dict(scale=10, rows=8000)) == pytest.approx([1.0, 1.0])
    middle = space.from_unit([0.5, 0.5])
    assert middle['scale'] == pytest.approx(5.0)
    assert middle['rows'] == 253 and isinstance(middle['rows'], int)       # sqrt(8 * 8000)
    assert space.to_unit(space.from_unit([0.3, 0.7])) == pytest.approx([0.3, 0.7], abs=0.01)
    assert space.from_unit([1.2, -0.1]) == dict(scale=10.0, rows=8)


def test_trials_go_through_start_boundary_and_rotation():
    assert [proposer.slot_of(n, 2, SETTINGS) for n in (0, 7)] == ['initial', 'initial']
    assert [proposer.slot_of(n, 2, SETTINGS) for n in (8, 11)] == ['boundary', 'boundary']
    rotation = [proposer.slot_of(n, 2, SETTINGS) for n in range(12, 12 + 2 * 12)]
    assert rotation[:12] == ['boundary', *NAMES] and rotation[12:] == rotation[:12]


def test_gp_learns_a_smooth_function_and_knows_where_it_has_no_data():
    rng = np.random.default_rng(0)
    x = rng.random((40, 2)) * [0.5, 1.0]                # nothing observed beyond x0 = 0.5
    y = np.sin(4 * x[:, 0]) + x[:, 1]
    gp = proposer.GP(x, y)
    mean, sd = gp.predict(x)
    assert np.abs(mean - y).max() < 0.1
    near, far = gp.predict([[0.25, 0.5]])[1][0], gp.predict([[0.95, 0.5]])[1][0]
    assert far > 3 * near
    # A running trial at the far point takes most of the uncertainty there.
    assert gp.with_points(np.array([[0.95, 0.5]])).predict([[0.95, 0.5]])[1][0] < 0.5 * far
    # Given settings, nothing is fitted.
    again = proposer.GP(x, y, theta=gp.theta)
    assert again.predict([[0.3, 0.3]])[0] == pytest.approx(gp.predict([[0.3, 0.3]])[0])
    assert proposer.relevance(gp.theta) == pytest.approx(proposer.relevance(again.theta))
    assert sum(proposer.relevance(gp.theta)) == pytest.approx(1.0)


def test_the_same_trials_give_the_same_proposal(history):
    finished, _, cache = history
    first = proposer.propose(DIMENSIONS, finished, [], SETTINGS, cache)
    second = proposer.propose(DIMENSIONS, finished, [], SETTINGS, cache)
    assert np.array_equal(first[0], second[0]) and first[1] == second[1]


def test_points_fill_the_space_and_keep_their_distance(history):
    finished, slots, _ = history
    points = np.array([trial['x'] for trial in finished])
    assert slots[:12] == ['initial'] * 12 and slots[12:18] == ['boundary'] * 6
    assert ((points >= 0) & (points <= 1)).all()
    distances = np.linalg.norm(points[:, None] - points[None], axis=-1) / np.sqrt(DIMENSIONS)
    assert distances[np.triu_indices(len(points), k=1)].min() >= proposer.MIN_DISTANCE * 0.999


def test_boundary_trials_go_to_the_fold_boundary(history):
    finished, slots, _ = history
    boundary = np.array([trial['x'][0] for trial, slot in zip(finished, slots) if slot == 'boundary'])
    # The fold is lost at x0 = 0.6; a random point is 0.26 away from it on average.
    assert np.abs(boundary - 0.6).mean() < 0.15


def test_category_trials_stay_where_the_fold_is_preserved(history):
    finished, slots, _ = history
    category = np.array([trial['x'][0] for trial, slot in zip(finished, slots) if slot in NAMES])
    assert len(category) > 20 and (category < 0.7).mean() > 0.85
    # Every category got its turn, also the one without values.
    assert {slot for slot in slots if slot in NAMES} == set(NAMES)


def test_running_trials_are_avoided(history):
    finished, _, cache = history
    x, _, _ = proposer.propose(DIMENSIONS, finished, [], SETTINGS, cache)
    other, _, _ = proposer.propose(DIMENSIONS, finished[:-1], [finished[-1]['x'], x], SETTINGS, cache)
    assert np.linalg.norm(other - x) / np.sqrt(DIMENSIONS) >= proposer.MIN_DISTANCE * 0.999


def test_too_few_results_keep_filling_the_space():
    finished, _, _ = simulate(3)
    occupied = [np.full(DIMENSIONS, 0.5)] * 30          # e.g. many trials still running
    _, slot, _ = proposer.propose(DIMENSIONS, finished, occupied, SETTINGS, {})
    assert slot == 'initial'


def test_the_cache_holds_the_fits_and_says_when_they_stop_moving(history):
    _, _, cache = history
    assert cache['fitted_at'] in range(50, 61) and 'tm' in cache['theta'] and 'ensemble' not in cache['theta']
    assert set(cache['relevance']['loops']) and len(cache['relevance']['loops']) == DIMENSIONS
    # 'loops' depends on x1 and 'termini' on x2: the surrogates found that.
    assert int(np.argmax(cache['relevance']['loops'])) == 1
    assert int(np.argmax(cache['relevance']['termini'])) == 2
    assert not proposer.mapped({}) and proposer.mapped(dict(stable=2))
