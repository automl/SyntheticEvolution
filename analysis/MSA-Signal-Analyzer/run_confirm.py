"""Stage 6: the points behind the claims, with all nine replicates. Runs inside a job.

    python -m analysis.MSA-Signal-Analyzer.run_confirm --config <yaml>

``analyze`` lists the points in ``results/analysis/confirm.json`` next to
the config: for every parameter that passed, five values along its line
through the real MSA. Each is predicted with three injection seeds times
three AF3 seeds, into ``<run>/problems/<problem>/confirm/<name>/``. In a
Slurm array, task k takes every ``controller.count``-th point. Finished
points are reused, so the same command resumes.
"""
from __future__ import annotations

import argparse
import json
import logging
import os

from hpo.pipeline import signals as stop_signals
from hpo.pipeline.run import repo_path

from . import config as configuration
from .trial import Problem, evaluate

logger = logging.getLogger(__name__)


def points_of(config_path) -> list:
    """(problem, point) of every point ``analyze`` listed for the run of this config."""
    path = repo_path(config_path).parent / 'results/analysis/confirm.json'
    if not path.is_file():
        raise SystemExit(f'No {path}: export the run and run analyze first.')
    return [(problem, point) for problem, listed in json.loads(path.read_text()).items() for point in listed]


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(name)s - %(levelname)s - %(message)s')
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--config', required=True)
    args = parser.parse_args(argv)
    config = configuration.load(args.config, to_run=True)
    root = configuration.prepare_run(config)
    points = points_of(args.config)
    task = os.environ.get('SLURM_ARRAY_TASK_ID')
    if task is not None:
        points = points[int(task)::config['controller'].get('count', 1)]
    stop_signals.install()
    problems = {}
    try:
        with stop_signals.trial_running():
            for name, point in points:
                if name not in problems:
                    problems[name] = Problem.load(config, root, *name.split('__'))
                result = evaluate(config, problems[name], point['parameters'],
                                  root / 'problems' / name / 'confirm' / point['name'], point['name'])
                logger.info('%s %s: TM-score %.3f, %d predictions', name, point['name'], result['tm'], len(result['runs']))
    except stop_signals.ControllerStop as stop:
        logger.error('Stopped: %s. Submit again to resume.', stop)
        raise SystemExit(stop_signals.EXIT_CODE) from stop


if __name__ == '__main__':
    main()
