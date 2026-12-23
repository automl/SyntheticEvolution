"""Stage 3: one controller of the exploration. Runs inside a job.

    python -m analysis.MSA-Signal-Analyzer.run_explore --config <yaml>

Every problem (one signal space on one target) is its own NePS run in
``<run>/problems/<target>__<signal>/neps/``. NePS keeps the trials and lets
several controllers work on one problem; the points come from ``Proposer``.

A controller goes through the problems round-robin and spends
``explore.chunk`` trials per visit. Controller k of a Slurm array starts k
steps into the list, so the controllers mostly work on different problems
and all problems advance together. A problem is done (``DONE.json``) when
its budget is used or its surrogates stopped moving. Submitting again
resumes.
"""
from __future__ import annotations

import argparse
import functools
import json
import logging
import os
import time
from pathlib import Path

from hpo import run_neps_hpo as hpo_controller
from hpo.pipeline import failures, signals
from hpo.pipeline.run import failure_limit_settings, write_json

from . import config as configuration, proposer
from .trial import Problem, evaluate

logger = logging.getLogger(__name__)

DONE = 'DONE.json'


class ProblemStopped(BaseException):
    """The failure limit stopped one problem. Not an Exception, so NePS does not go on sampling it."""


def sampled_trials(neps_root: Path) -> int:
    """Trials NePS has sampled for a problem so far (finished, failed or running)."""
    return len(hpo_controller.read_trials(neps_root)) if (neps_root / 'configs').is_dir() else 0


def order_for(problems: list, controller: int, count: int) -> list:
    """The problems, starting where this controller's share of the list begins."""
    start = (controller * len(problems)) // max(count, 1) % max(len(problems), 1)
    return problems[start:] + problems[:start]


def explore(config: dict, root: Path, controller: int = 0, loaded=None) -> None:
    """Work through the problems until all are done or the job time is nearly up."""
    import neps

    settings = config['explore']
    limit = failure_limit_settings(config.get('failures'))
    time_left = hpo_controller.job_time_left()
    deadline = None if time_left is None else time.monotonic() + time_left - signals.STOP_MARGIN_SECONDS
    durations = []
    loaded = {} if loaded is None else loaded
    order = order_for(configuration.problems(config), controller, config['controller'].get('count', 1))

    def visit(target: str, signal: str) -> bool:
        """Spend one chunk on a problem; False if the problem is done or stopped."""
        directory = root / 'problems' / f'{target}__{signal}'
        neps_root = directory / 'neps'
        if (directory / DONE).is_file() or (directory / failures.STOPPED).is_file():
            return False
        if (target, signal) not in loaded:
            loaded[target, signal] = Problem.load(config, root, target, signal)
        problem = loaded[target, signal]
        space = problem.space()
        budget = max(1, round(settings['budget_per_parameter'] * len(space)))
        left = budget - sampled_trials(neps_root)
        reason = 'budget used' if left <= 0 else (
            'surrogates stopped moving' if proposer.mapped(proposer.read_cache(directory)) else None)
        if reason:
            write_json(directory / DONE, dict(reason=reason, trials=budget - left, budget=budget))
            logger.info('%s is done: %s', problem.name, reason)
            return False

        def evaluate_pipeline(pipeline_directory, **parameters):
            trial_id = hpo_controller.current_trial().id
            # Stop before running, as the HPO controller does: a signal between
            # trials, the failure limit of this problem, or too little time left.
            if signals.requested():
                hpo_controller.stop_trial(
                    trial_id, neps_root,
                    f'{failures.STOPPED_MARKER} {signals.requested()} received before the trial started',
                    signals.EXIT_CODE)
            exceeded = hpo_controller.check_failure_limit(directory, neps_root, limit)
            if exceeded is not None and failures.write_stop(directory, dict(exceeded, time=time.time())):
                logger.error('FAILURE LIMIT EXCEEDED for %s: %s', problem.name, exceeded['reason'])
            if (directory / failures.STOPPED).is_file():
                # Only this problem stops; the controller goes on with the others.
                try:
                    hpo_controller.stop_trial(
                        trial_id, neps_root, f'{failures.STOPPED_MARKER} failure limit of {problem.name}',
                        failures.FAILURE_LIMIT_EXIT_CODE)
                except SystemExit:
                    raise ProblemStopped(problem.name) from None
            if deadline is not None and durations and deadline - time.monotonic() < max(durations):
                hpo_controller.stop_trial(
                    trial_id, neps_root,
                    f'{failures.STOPPED_MARKER} not enough time left for another trial', 0)
            started = time.monotonic()
            try:
                with signals.trial_running():
                    result = evaluate(config, problem, parameters, Path(pipeline_directory) / 'artifacts', trial_id)
            except BaseException as error:
                if isinstance(error, signals.ControllerStop) or signals.requested():
                    hpo_controller.stop_trial(trial_id, neps_root, f'[timeout] {error}', signals.EXIT_CODE)
                durations.append(time.monotonic() - started)
                raise
            durations.append(time.monotonic() - started)
            # NePS stores ``info_dict`` as the report's ``extra``, which the proposer reads back.
            return dict(objective_to_minimize=result['score'], info_dict=dict(
                tm=result['tm'], mean=result['mean'], spread=result['spread'], runs=len(result['runs'])))

        run = dict(
            evaluate_pipeline=evaluate_pipeline,
            root_directory=neps_root,
            optimizer=functools.partial(
                proposer.Proposer, bounds=json.dumps(space), directory=str(directory),
                initial_per_parameter=settings['initial_per_parameter'], refit_every=settings['refit_every'],
                fold_tm=config['fold_tm'], seed=config['seed']),
            evaluations_to_spend=min(settings['chunk'], left),
            ignore_errors=True,
            objective_value_on_error=1.0,
        )
        # The proposer brings its own bounds; NePS only needs the names once.
        if not (neps_root / 'pipeline_space.pkl').is_file():
            run['pipeline_space'] = {
                name: (neps.Integer if isinstance(spec['lower'], int) and isinstance(spec['upper'], int)
                       else neps.Float)(lower=spec['lower'], upper=spec['upper'], log=bool(spec.get('log')))
                for name, spec in space.items()}
        logger.info('%s: up to %d trials (%d of %d left)', problem.name, run['evaluations_to_spend'], left, budget)
        try:
            try:
                neps.run(**run)
            except neps.exceptions.NePSError as error:
                # Two controllers created the same space at once; see hpo.run_neps_hpo.
                if 'pipeline_space' not in run or not hpo_controller.is_space_mismatch(error):
                    raise
                neps.run(**{key: value for key, value in run.items() if key != 'pipeline_space'})
        except ProblemStopped:
            return False
        return True

    while any([visit(target, signal) for target, signal in order]):
        if signals.requested():
            break
    logger.info('Controller %d has nothing left to do', controller)


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(name)s - %(levelname)s - %(message)s')
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--config', required=True)
    args = parser.parse_args(argv)
    config = configuration.load(args.config, to_run=True)
    root = configuration.prepare_run(config)
    for target, _ in configuration.problems(config):
        if not (root / 'references' / target / 'reference.json').is_file():
            raise SystemExit(f'No reference for {target} in {root / "references"}; run the references first.')
    signals.install()
    explore(config, root, controller=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))


if __name__ == '__main__':
    main()
