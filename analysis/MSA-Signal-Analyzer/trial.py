"""One evaluation: MSAs in, AF3 predictions, feature clouds and the trial result out.

``predict`` is shared by the reference runs and the exploration. ``Problem``
is one signal space on one target; ``evaluate`` runs one of its points.
"""
from __future__ import annotations

import io
import json
import logging
import tarfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import hpo.pipeline.archive as archive
import hpo.pipeline.trial as hpo_trial
from hpo.pipeline.run import scratch_root, write_json

from . import af3_input, config as configuration, scoring
from .a3m import Msa
from .features import analyzer
from .features.categories import elements
from .features.structure import load_prediction
from .prepare import load_baseline
from .signals import SIGNALS

logger = logging.getLogger(__name__)

ARCHIVE = 'predictions.tar.gz'
CLOUD = 'cloud.npz'
RESULT = 'trial_result.json'
# What ``keep_predictions: cloud`` keeps of each prediction besides the cloud.
SMALL = ('_model.cif', '_summary_confidences.json', 'ranking_scores.csv')
# AF3 seeds of the predictions of a point. The same at every point, so the
# difference between two points does not carry the difference between seeds.
AF3_SEEDS = (1, 2, 3)
ROWS = 'rows'               # the depth axis of every space: number of MSA rows kept
MIN_ROWS = 8
FULL_EVERY = 10             # every tenth trial gets injection seeds x AF3 seeds
NEFF_SAMPLE = 500           # rows from which the Neff of an injected MSA is estimated


def read_clouds(path) -> dict:
    """name -> cloud of every prediction in a trial archive."""
    clouds = {}
    with tarfile.open(path, 'r:gz') as tar:
        for member in tar.getmembers():
            if member.isfile() and member.name.endswith('/' + CLOUD):
                with tar.extractfile(member) as stream:
                    clouds[member.name.split('/')[0]] = analyzer.load(io.BytesIO(stream.read()))
    return clouds


def predict(config: dict, inputs: dict, trial_directory) -> dict:
    """Predict AF3 inputs (name -> input dict) and return name -> feature cloud.

    Publishes one archive with AF3's output and the cloud of every
    prediction. A trial directory that already holds the archive of the same
    names is not predicted again. Names must be lowercase letters, digits
    and underscores, so AF3 keeps them as folder names.
    """
    trial_directory = Path(trial_directory)
    trial_directory.mkdir(parents=True, exist_ok=True)
    target = trial_directory / ARCHIVE
    if target.is_file():
        clouds = read_clouds(target)
        if set(clouds) == set(inputs):
            logger.info('Reusing the predictions in %s', target)
            return clouds
    archive.remove_stale_temporaries(trial_directory)
    with hpo_trial.trial_scratch(scratch_root(config)) as scratch:
        paths = {}
        for name, data in inputs.items():
            paths[name] = scratch / 'inputs' / f'{name}.json'
            write_json(paths[name], data)
        output, log = scratch / 'af3', scratch / 'af3.log'
        try:
            hpo_trial.run_af3(paths, output, log, config)
            missing = sorted(set(inputs) - set(hpo_trial.af3_predictions(output, log)))
            if missing:
                raise RuntimeError(f'AF3 finished without a valid model for {missing[0]}')
        except BaseException as error:
            # The log is in scratch and gone after the trial; keep its end.
            tail = log.read_text(errors='replace')[-20000:] if log.is_file() else ''
            write_json(trial_directory / 'failure_report.json', dict(
                stage='af3', error_type=type(error).__name__, message=str(error), log=tail))
            raise
        clouds = {}
        for name in inputs:
            folder = output / name
            clouds[name] = analyzer.analyze(load_prediction(folder))
            analyzer.save(clouds[name], folder / CLOUD)
            if config.get('keep_predictions', 'all') == 'cloud':
                for path in sorted(folder.rglob('*'), reverse=True):
                    if path.is_dir():
                        path.rmdir()
                    elif path.name != CLOUD and not path.name.endswith(SMALL):
                        path.unlink()
        archive.publish(output, target)
    (trial_directory / 'failure_report.json').unlink(missing_ok=True)
    return clouds


@dataclass
class Problem:
    """One signal space on one target, with everything a trial of it needs."""
    target: str
    signal: str
    module: object      # the signal's module, or the Joint of a joint space
    baseline: Msa
    state: dict
    context: dict
    reference: scoring.Reference

    @property
    def name(self) -> str:
        return f'{self.target}__{self.signal}'

    @classmethod
    def load(cls, config: dict, run_root, target: str, signal: str) -> 'Problem':
        prepared = Path(run_root) / 'prepare' / target
        baseline, state = load_baseline(prepared, signal)
        with np.load(prepared / 'context.npz') as context:
            context = dict(context)
        reference = scoring.Reference.load(Path(run_root) / 'references' / target)
        return cls(target, signal, configuration.signal(config, signal), baseline, state, context, reference)

    def space(self) -> dict:
        """name -> dict(lower, upper[, log]) of the signal's parameters and the depth axis."""
        space = {name: dict(lower=spec['lower'], upper=spec['upper'])
                 for name, spec in self.module.PARAMETERS.items()}
        space[ROWS] = dict(lower=min(MIN_ROWS, self.baseline.rows), upper=self.baseline.rows, log=True)
        return space


def replicates(trial_id) -> list:
    """(injection seed index, AF3 seed) of the predictions of a trial.

    Three paired predictions. Every tenth trial, and every point of the
    confirm stage (its id is a name, not a number), gets all nine
    combinations, to split the noise into injection and AF3 seed.
    """
    if not str(trial_id).isdigit() or int(trial_id) % FULL_EVERY == 0:
        return [(injection, seed) for injection in range(len(AF3_SEEDS)) for seed in AF3_SEEDS]
    return list(enumerate(AF3_SEEDS))


def evaluate(config: dict, problem: Problem, parameters: dict, trial_directory, trial_id) -> dict:
    """Run one point of a problem; write and return the trial result.

    ``parameters`` holds the signal's parameters and ``rows``. Per prediction:
    inject the signal into the baseline, keep ``rows`` rows at random, log
    what every configured signal now measures (the realized parameters),
    predict, describe against the reference.
    """
    trial_directory = Path(trial_directory)
    result_path = trial_directory / RESULT
    if result_path.is_file():
        return json.loads(result_path.read_text())
    signal = problem.module
    signal_parameters = {name: float(parameters[name]) for name in signal.PARAMETERS}
    rows = int(parameters[ROWS])

    inputs, runs, injected = {}, [], {}
    for injection, seed in replicates(trial_id):
        if injection not in injected:
            rng = configuration.rng(config['seed'], problem.name, trial_id, injection)
            msa = signal.inject(problem.baseline, problem.state, signal_parameters, problem.context, rng)
            msa = msa.subsample(rows, rng)
            injected[injection] = msa, dict(
                neff=round(msa.neff(sample=NEFF_SAMPLE, rng=rng), 1),
                realized={name: SIGNALS[name].recover(msa, problem.context) for name in config['signals']},
            )
        name = f'i{injection}_s{seed}'
        inputs[name] = af3_input.build(name, injected[injection][0], seed)
        runs.append(dict(name=name, injection=injection, af3_seed=seed, **injected[injection][1]))

    clouds = predict(config, inputs, trial_directory)
    for run in runs:
        cloud = clouds[run['name']]
        run.update(problem.reference.describe(cloud), whole=cloud['whole'],
                   # Where each helix and strand of the first reference prediction is in this one.
                   elements=elements(cloud, problem.reference.clouds[0]))
    result = dict(
        problem=problem.name, trial_id=str(trial_id), parameters={**signal_parameters, ROWS: rows},
        **scoring.trial_score(runs, config['fold_tm']), runs=runs,
    )
    write_json(result_path, result)
    return result
