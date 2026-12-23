"""Stage 3 with AF3 replaced: two controllers over two problems, through the real NePS runtime."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from conftest import ROOT, load

run_explore = load('run_explore')
proposer = load('proposer')
trial = load('trial')

# A controller process whose AF3 is the stand-in of conftest.py.
CONTROLLER = '''
import sys
sys.path[:0] = [{tests!r}, {root!r}]
import conftest, hpo.pipeline.trial
hpo.pipeline.trial.run_af3 = conftest.FakeAF3()
conftest.load('run_explore').main(['--config', {config!r}])
'''


def test_controllers_start_at_different_problems():
    problems = [('a', 1), ('a', 2), ('b', 1), ('b', 2)]
    assert run_explore.order_for(problems, 0, 2) == problems
    assert run_explore.order_for(problems, 1, 2) == problems[2:] + problems[:2]
    assert run_explore.order_for(problems, 5, 8)[0] == ('b', 1)
    assert sorted(run_explore.order_for(problems, 3, 4)) == sorted(problems)
    assert run_explore.order_for(problems[:1], 3, 4) == problems[:1]


@pytest.fixture(scope='module')
def explored(world):
    """Both problems of the world, explored by two controllers at the same time."""
    pytest.importorskip('neps', reason='NePS needs Python 3.10 or newer: run with the controller environment')
    code = CONTROLLER.format(tests=os.path.dirname(__file__), root=str(ROOT), config=str(world['config']))
    controllers = [
        subprocess.Popen([sys.executable, '-c', code], cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=dict(os.environ, SLURM_ARRAY_TASK_ID=str(index)))
        for index in range(2)]
    logs = [controller.communicate(timeout=900)[0] for controller in controllers]
    assert [controller.returncode for controller in controllers] == [0, 0], '\\n'.join(logs)[-4000:]
    return world['root'] / 'problems', logs


def results(directory):
    return [json.loads(path.read_text()) for path in sorted(directory.glob(f'neps/configs/*/artifacts/{trial.RESULT}'))]


def test_every_problem_is_explored_to_its_budget(explored):
    problems, _ = explored
    assert sorted(path.name for path in problems.iterdir()) == [
        'p2__class_tolerance', 'p2__deletions', 'p2__deletions+class_tolerance']
    for name, dimensions in (('p2__deletions', 5), ('p2__class_tolerance', 6), ('p2__deletions+class_tolerance', 3)):
        done = json.loads((problems / name / run_explore.DONE).read_text())
        budget = 2 * dimensions                       # budget_per_parameter: 2
        assert done['reason'] == 'budget used' and done['budget'] == budget
        finished = results(problems / name)
        # Two controllers may both start their last chunk: at most one chunk over.
        assert budget <= len(finished) <= budget + 4
        assert all(result['problem'] == name and 0 < result['score'] <= 1 for result in finished)
        assert (problems / name / proposer.CACHE).is_file()


def test_no_point_is_evaluated_twice_and_all_stay_in_bounds(explored, world):
    problems, _ = explored
    config = load('config').load(world['config'], to_run=True)
    for name in ('p2__deletions', 'p2__class_tolerance', 'p2__deletions+class_tolerance'):
        problem = trial.Problem.load(config, world['root'], *name.split('__'))
        space = proposer.Space(problem.space())
        points = np.array([space.to_unit(result['parameters']) for result in results(problems / name)])
        assert len({tuple(np.round(point, 6)) for point in points}) == len(points)
        for result in results(problems / name):
            for key, spec in problem.space().items():
                assert spec['lower'] <= result['parameters'][key] <= spec['upper']
            assert isinstance(result['parameters']['rows'], int)


def test_both_controllers_worked_and_the_proposer_saw_the_results(explored):
    problems, logs = explored
    assert all('up to' in log for log in logs)                         # each controller ran trials
    cache = json.loads((problems / 'p2__deletions' / proposer.CACHE).read_text())
    # After the start the proposer modelled finished trials: it fitted the TM-score surrogate.
    assert 'tm' in cache['theta'] and cache['fitted_at'] >= 6
    summary = problems / 'p2__deletions/neps/summary'
    assert summary.is_dir()                                            # NePS's own files, for the export tooling
    ten = [result for result in results(problems / 'p2__deletions') if result['trial_id'] == '10']
    assert len(ten) == 1 and len(ten[0]['runs']) == 9                  # every tenth trial: full replicates


def test_running_again_does_nothing(explored, world):
    problems, _ = explored
    before = {name: len(results(problems / name)) for name in ('p2__deletions', 'p2__class_tolerance')}
    configuration = load('config')
    run_explore.explore(configuration.load(world['config'], to_run=True), world['root'])
    assert {name: len(results(problems / name)) for name in before} == before


def test_export_analysis_and_groups_run_on_the_explored_world(explored, world, tmp_path):
    """The remaining stages, end to end on what the two controllers produced."""
    configuration, export, analyze, derive_groups = (load(name) for name in ('config', 'export', 'analyze', 'derive_groups'))
    results = tmp_path / 'results'
    counts = export.export(configuration.load(world['config']), world['root'], results, include_archives=True)
    assert set(counts) == {'p2__deletions', 'p2__class_tolerance', 'p2__deletions+class_tolerance'}
    assert all(count['done'] and count['failed'] == 0 and count['trials'] >= 6 for count in counts.values())
    lines = (results / 'problems/p2__deletions/trials.jsonl').read_text().splitlines()
    assert len(lines) == counts['p2__deletions']['trials'] and json.loads(lines[0])['trial_id'] == '1'
    assert (results / 'references/p2/summary.json').is_file() and (results / 'prepare/p2/recovered.json').is_file()
    assert len(list((results / 'problems/p2__deletions/archives').glob('*.tar.gz'))) == len(lines)

    analyze.main([str(results)])
    assert (results / 'analysis/effects.csv').is_file() and (results / 'analysis/p2__deletions.png').is_file()
    derive_groups.main([str(results)])
    found = json.loads((results / 'analysis/groups.json').read_text())
    # A dozen trials are too few to say which signals move each other.
    assert found['groups'] == [] and found['moves'] == {}
    assert (results / 'analysis/realized.csv').is_file()


def test_the_confirm_stage_predicts_the_listed_points_with_all_replicates(explored, world):
    configuration, export, run_confirm = (load(name) for name in ('config', 'export', 'run_confirm'))
    config = configuration.load(world['config'], to_run=True)
    problem = trial.Problem.load(config, world['root'], 'p2', 'deletions')
    real = {key: (spec['upper'] if key == 'rows' else 1.0) for key, spec in problem.space().items()}
    listed = world['directory'] / 'results/analysis/confirm.json'
    listed.parent.mkdir(parents=True)
    listed.write_text(json.dumps({'p2__deletions': [dict(name='mean_scale_0', parameters=real)]}))
    run_confirm.main(['--config', str(world['config'])])
    before = world['fake'].predictions
    run_confirm.main(['--config', str(world['config'])])            # a finished point is not predicted again
    assert world['fake'].predictions == before
    export.export(config, world['root'], world['directory'] / 'results')
    lines = (world['directory'] / 'results/problems/p2__deletions/confirm.jsonl').read_text().splitlines()
    point = json.loads(lines[0])
    assert len(lines) == 1 and point['trial_id'] == 'mean_scale_0' and len(point['runs']) == 9
    assert len(point['runs'][0]['elements'][0]) == 6
