"""Submission without Slurm: the checks and the sbatch command."""
import pytest

from conftest import load

submit = load('submit')


@pytest.fixture
def sbatch(monkeypatch):
    """Capture the sbatch command; the HPO environment check (AF3 module, model) passes."""
    commands = []
    monkeypatch.setattr(submit, 'command', lambda args: commands.append(args) or '4242')
    monkeypatch.setattr(submit.environment, 'check_environment', lambda config, mode: [])
    monkeypatch.setattr('builtins.input', lambda prompt: 'y')
    return commands


def test_references_are_one_job_per_target(world, sbatch, capsys):
    submit.main(['--config', str(world['config']), '--stage', 'references'])
    command = sbatch[0]
    # The world has one target, so there is no array.
    assert command[0] == 'sbatch' and not any(part.startswith('--array') for part in command)
    assert command[-2:] == ['analysis.MSA-Signal-Analyzer.run_references', str(world['config'])]
    assert command[-5].endswith('hpo/slurm/controller.slurm') and command[-4] == 'none'
    assert capsys.readouterr().out.strip() == '4242'


def test_exploration_is_an_array_of_controllers(world, sbatch):
    submit.main(['--config', str(world['config']), '--stage', 'explore'])
    assert '--array=0-1' in sbatch[0] and sbatch[0][-2] == 'analysis.MSA-Signal-Analyzer.run_explore'


def test_exploration_can_wait_for_the_references(world, sbatch):
    moved = world['root'] / 'references/p2/reference.json'
    moved.rename(moved.with_suffix('.away'))
    try:
        submit.main(['--config', str(world['config']), '--stage', 'explore', '--after', '4242'])
    finally:
        moved.with_suffix('.away').rename(moved)
    assert '--dependency=afterany:4242' in sbatch[0]


def test_resuming_asks_first(world, sbatch, monkeypatch):
    monkeypatch.setattr('builtins.input', lambda prompt: 'n')
    with pytest.raises(SystemExit, match='cancelled'):
        submit.main(['--config', str(world['config']), '--stage', 'references'])
    assert sbatch == []


def test_problems_are_reported_before_queueing(world, sbatch, monkeypatch):
    monkeypatch.setattr(submit.environment, 'check_environment', lambda config, mode: ['model_dir: missing'])
    moved = world['root'] / 'references/p2/reference.json'
    moved.rename(moved.with_suffix('.away'))
    try:
        with pytest.raises(SystemExit) as stop:
            submit.main(['--config', str(world['config']), '--stage', 'explore'])
    finally:
        moved.with_suffix('.away').rename(moved)
    assert '2 problem(s)' in str(stop.value) and 'model_dir' in str(stop.value)
    assert 'run the references first' in str(stop.value) and sbatch == []


def test_the_confirm_stage_needs_the_points_of_the_analysis(world, sbatch):
    listed = world['directory'] / 'results/analysis/confirm.json'
    if not listed.is_file():
        with pytest.raises(SystemExit, match='run analyze first'):
            submit.main(['--config', str(world['config']), '--stage', 'confirm'])
        listed.parent.mkdir(parents=True)
        listed.write_text('{}')
    submit.main(['--config', str(world['config']), '--stage', 'confirm'])
    assert '--array=0-1' in sbatch[0] and sbatch[0][-2] == 'analysis.MSA-Signal-Analyzer.run_confirm'
