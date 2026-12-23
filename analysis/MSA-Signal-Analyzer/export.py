"""Copy the compact results of a run next to its config, for the local analysis.

    python -m analysis.MSA-Signal-Analyzer.export --config <yaml> [--include-archives]

Writes ``<config directory>/results/``:

- ``run_metadata.json``,
- ``prepare/<target>/recovered.json``,
- ``references/<target>/reference.json`` and ``summary.json``,
- ``problems/<target>__<signal>/trials.jsonl``: one line per finished trial
  (its ``trial_result.json``), plus ``DONE.json``, the proposer's cache,
  NePS's ``summary/``, the failure reports, and ``confirm.jsonl`` with the
  points of the confirm stage.

``--include-archives`` also copies every trial's predictions (AF3 output and
feature clouds) to ``problems/<name>/archives/<trial>.tar.gz``. On Helix, run
this inside a job.
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

from hpo.pipeline.run import repo_path

from . import config as configuration
from .proposer import CACHE
from .run_explore import DONE
from .trial import ARCHIVE, RESULT


def copy(source: Path, destination: Path) -> None:
    if source.is_file():
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)


def export(config: dict, root: Path, destination: Path, include_archives: bool = False) -> dict:
    """Copy the results; returns how many trials and failures each problem has."""
    copy(root / 'run_metadata.json', destination / 'run_metadata.json')
    for target in config['targets']:
        name = target['id']
        copy(root / 'prepare' / name / 'recovered.json', destination / 'prepare' / name / 'recovered.json')
        for file in ('reference.json', 'summary.json'):
            copy(root / 'references' / name / file, destination / 'references' / name / file)
    counts = {}
    for target, signal in configuration.problems(config):
        problem = f'{target}__{signal}'
        source, out = root / 'problems' / problem, destination / 'problems' / problem
        if not source.is_dir():
            continue
        out.mkdir(parents=True, exist_ok=True)
        for file in (DONE, CACHE):
            copy(source / file, out / file)
        if (source / 'neps/summary').is_dir():
            shutil.copytree(source / 'neps/summary', out / 'summary', dirs_exist_ok=True)
        trials = failed = 0
        with open(out / 'trials.jsonl', 'w') as lines:
            for trial in sorted((source / 'neps/configs').glob('config_*'),
                                key=lambda path: int(path.name.split('_')[1])):
                artifacts = trial / 'artifacts'
                if (artifacts / RESULT).is_file():
                    lines.write(json.dumps(json.loads((artifacts / RESULT).read_text())) + '\n')
                    trials += 1
                    if include_archives:
                        copy(artifacts / ARCHIVE, out / 'archives' / f"{trial.name.split('_')[1]}.tar.gz")
                elif (artifacts / 'failure_report.json').is_file():
                    copy(artifacts / 'failure_report.json', out / 'errors' / f'{trial.name}.json')
                    failed += 1
        confirmed = sorted((source / 'confirm').glob(f'*/{RESULT}'))
        if confirmed:
            (out / 'confirm.jsonl').write_text(''.join(
                json.dumps(json.loads(path.read_text())) + '\n' for path in confirmed))
        counts[problem] = dict(trials=trials, failed=failed, done=(source / DONE).is_file())
    (destination / 'manifest.json').write_text(json.dumps(counts, indent=2))
    return counts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--config', required=True)
    parser.add_argument('--include-archives', action='store_true')
    args = parser.parse_args(argv)
    config = configuration.load(args.config)
    destination = repo_path(args.config).parent / 'results'
    counts = export(config, configuration.run_root(config), destination, args.include_archives)
    for problem, count in counts.items():
        state = 'done' if count['done'] else 'running'
        print(f"{problem}: {count['trials']} trials, {count['failed']} failed, {state}")
    print(f'Exported to {destination}')


if __name__ == '__main__':
    main()
