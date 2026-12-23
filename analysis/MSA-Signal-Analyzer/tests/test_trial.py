"""One point of a problem, with AF3 replaced."""
import json

import numpy as np
import pytest

from conftest import load

configuration = load('config')
trial = load('trial')
signals = load('signals')
categories = load('features.categories')


@pytest.fixture(scope='module')
def setup(world):
    config = configuration.load(world['config'], to_run=True)
    return config, trial.Problem.load(config, world['root'], 'p2', 'deletions')


def real_point(problem):
    point = {name: spec['real'] for name, spec in signals.SIGNALS[problem.signal].PARAMETERS.items()}
    return {**point, trial.ROWS: problem.baseline.rows}


def test_the_space_is_the_signal_plus_the_depth_axis(setup):
    _, problem = setup
    space = problem.space()
    assert set(space) == {*signals.SIGNALS['deletions'].PARAMETERS, 'rows'}
    assert space['rows'] == dict(lower=8, upper=problem.baseline.rows, log=True)
    assert problem.name == 'p2__deletions'


def test_a_trial_gets_three_predictions_and_every_tenth_nine():
    assert trial.replicates('7') == [(0, 1), (1, 2), (2, 3)]
    assert len(trial.replicates('10')) == 9 and len({i for i, _ in trial.replicates('10')}) == 3
    assert len(trial.replicates('mean_scale_0')) == 9          # a point of the confirm stage


def test_a_point_is_predicted_described_and_stored(setup, tmp_path):
    config, problem = setup
    result = trial.evaluate(config, problem, real_point(problem), tmp_path / 'trial', '1')
    assert 0 < result['score'] <= 1 and set(result['mean']) == set(categories.NAMES)
    assert [run['name'] for run in result['runs']] == ['i0_s1', 'i1_s2', 'i2_s3']
    for run in result['runs']:
        assert set(run['realized']) == set(config['signals'])          # every signal is measured
        assert run['neff'] > 1 and 0 < run['tm'] <= 1
        assert set(run['z']) == set(run['e']) == set(categories.NAMES)
    stored = json.loads((tmp_path / 'trial' / trial.RESULT).read_text())
    assert stored['parameters'] == result['parameters'] and stored['problem'] == 'p2__deletions'
    clouds = trial.read_clouds(tmp_path / 'trial' / trial.ARCHIVE)
    assert set(clouds) == {'i0_s1', 'i1_s2', 'i2_s3'} and 'flexibility' in clouds['i0_s1']['residue']


def test_real_parameters_reproduce_the_reference_predictions(setup, tmp_path):
    """Both signals are exact: the injected MSA is the real one, so AF3 gets the reference input."""
    config, problem = setup
    result = trial.evaluate(config, problem, real_point(problem), tmp_path / 'trial', '1')
    for run in result['runs']:
        assert run['realized']['deletions'] == pytest.approx(
            signals.SIGNALS['deletions'].recover(_real(setup), problem.context))


def _real(setup):
    _, problem = setup
    signal = signals.SIGNALS[problem.signal]
    parameters = {name: spec['real'] for name, spec in signal.PARAMETERS.items()}
    return signal.inject(problem.baseline, problem.state, parameters, problem.context, np.random.default_rng(0))


def test_parameters_reach_the_msa(setup, tmp_path):
    config, problem = setup
    point = {**real_point(problem), 'mean_scale': 0.0, trial.ROWS: 20}
    result = trial.evaluate(config, problem, point, tmp_path / 'trial', '2')
    assert result['parameters']['rows'] == 20
    assert all(run['realized']['deletions']['mean_length'] == 0 for run in result['runs'])
    assert all(run['neff'] <= 20 for run in result['runs'])


def test_a_finished_trial_is_not_predicted_again(setup, tmp_path, world):
    config, problem = setup
    first = trial.evaluate(config, problem, real_point(problem), tmp_path / 'trial', '3')
    before = world['fake'].predictions
    assert trial.evaluate(config, problem, real_point(problem), tmp_path / 'trial', '3') == first
    assert world['fake'].predictions == before


def test_keeping_only_the_cloud_makes_small_archives(setup, tmp_path):
    config, problem = setup
    trial.evaluate(config, problem, real_point(problem), tmp_path / 'all', '4')
    trial.evaluate(dict(config, keep_predictions='cloud'), problem, real_point(problem), tmp_path / 'cloud', '4')
    small, large = ((tmp_path / name / trial.ARCHIVE).stat().st_size for name in ('cloud', 'all'))
    assert small < 0.5 * large
    assert set(trial.read_clouds(tmp_path / 'cloud' / trial.ARCHIVE)) == {'i0_s1', 'i1_s2', 'i2_s3'}


def test_a_failed_prediction_leaves_a_report(setup, tmp_path, monkeypatch):
    config, problem = setup

    def broken(af3_inputs, output, log_path, config):
        log_path.write_text('out of memory\n')
        raise RuntimeError('AF3 died')

    monkeypatch.setattr('hpo.pipeline.trial.run_af3', broken)
    with pytest.raises(RuntimeError, match='AF3 died'):
        trial.evaluate(config, problem, real_point(problem), tmp_path / 'trial', '5')
    report = json.loads((tmp_path / 'trial/failure_report.json').read_text())
    assert report['stage'] == 'af3' and 'out of memory' in report['log']
    assert not (tmp_path / 'trial' / trial.RESULT).exists()
