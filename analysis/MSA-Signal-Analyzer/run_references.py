"""Stage 2: the reference predictions of every target. Runs inside a job.

    python -m analysis.MSA-Signal-Analyzer.run_references --config <yaml>

In a Slurm array, task k does target k; without an array, all targets.

Per target, in ``<run>/references/<target>/``, one folder per set of
predictions:

- ``real``: the real MSA with ``references.seeds`` AF3 seeds. These are the
  reference predictions every other prediction is compared with.
- ``original``: the unpaired and the paired MSA text exactly as AF3 searched
  them. Must equal ``real`` seed for seed, else ``a3m.py`` does not read an
  MSA as AF3 does, or AF3 uses the paired MSA of a single chain after all.
- ``lowercase``: the real MSA with other lowercase letters. Must equal
  ``real`` as well: AF3 only counts them.
- ``query_only`` and ``column_shuffle``: the floor, and column profiles alone.
- ``baseline_<signal>`` and ``sanity_<signal>``: the zero point of a space,
  and the signal put back at its real parameters.
- ``depth_<n>``: the real MSA at fewer rows, the depth series.

Then ``reference.json`` and ``clouds/`` (noise unit, quality pattern, the
reference clouds) and ``summary.json`` (every set described against the
reference). Finished sets are reused, so the same command resumes.
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import os
from pathlib import Path

import numpy as np

from hpo.pipeline import signals as stop_signals
from hpo.pipeline.run import write_json

from . import af3_input, config as configuration, scoring
from .a3m import Msa
from .prepare import find_msa, load_baseline
from .signals.edits import shuffle_columns
from .trial import AF3_SEEDS, MIN_ROWS, predict

logger = logging.getLogger(__name__)


def depths(rows: int, count: int) -> list:
    """``count`` row numbers between the smallest MSA and the full one, evenly spaced on a log scale."""
    low = min(MIN_ROWS, rows)
    values = np.exp(np.linspace(np.log(low), np.log(rows), count + 1)[:-1])
    return sorted({int(round(value)) for value in values} - {rows})


def reference_sets(config: dict, target: dict, root: Path):
    """Yield (name, AF3 inputs) of every set of reference predictions of a target, one at a time."""
    name = target['id']
    prepared = root / 'prepare' / name
    real = Msa.load(prepared / 'real.npz')
    with np.load(prepared / 'context.npz') as context:
        context = dict(context)

    def rng(*parts):
        return configuration.rng(config['seed'], name, 'references', *parts)

    def paired(make):
        """Three predictions, each with its own edit seed and AF3 seed."""
        return {f'i{index}_s{seed}': af3_input.build(f'i{index}_s{seed}', make(index), seed)
                for index, seed in enumerate(AF3_SEEDS)}

    def crossed(make):
        """Three edit seeds times three AF3 seeds."""
        msas = [make(index) for index in range(len(AF3_SEEDS))]
        return {f'i{index}_s{seed}': af3_input.build(f'i{index}_s{seed}', msa, seed)
                for index, msa in enumerate(msas) for seed in AF3_SEEDS}

    yield 'real', {f's{seed}': af3_input.build(f's{seed}', real, seed)
                   for seed in range(1, config['references']['seeds'] + 1)}

    path = find_msa(config['real_msas'], name)
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt') as stream:
        original = json.load(stream)['sequences'][0]['protein']
    inputs = paired(lambda index: real)
    for data in inputs.values():
        data['sequences'][0]['protein'].update(
            unpairedMsa=original['unpairedMsa'], pairedMsa=original.get('pairedMsa') or '')
    yield 'original', inputs
    yield 'lowercase', {f'i{index}_s{seed}': af3_input.build(f'i{index}_s{seed}', real, seed, filler='w')
                        for index, seed in enumerate(AF3_SEEDS)}

    query_only = Msa(real.residues[:1], real.deletions[:1])
    yield 'query_only', paired(lambda index: query_only)
    yield 'column_shuffle', crossed(lambda index: shuffle_columns(real, rng('column_shuffle', index)))

    for signal_name in configuration.spaces(config):
        signal = configuration.signal(config, signal_name)
        baseline, state = load_baseline(prepared, signal_name)
        parameters = {key: spec['real'] for key, spec in signal.PARAMETERS.items()}
        yield f'baseline_{signal_name}', paired(lambda index: baseline)
        yield f'sanity_{signal_name}', paired(
            lambda index: signal.inject(baseline, state, parameters, context, rng(signal_name, index)))

    for rows in depths(real.rows, config['references']['depths']):
        yield f'depth_{rows}', crossed(lambda index: real.subsample(rows, rng('depth', rows, index)))


def identical(first: dict, second: dict) -> bool:
    """Whether two sets hold the same structures for the names they share."""
    shared = sorted(set(first) & set(second))
    return bool(shared) and all(
        np.array_equal(first[key]['matrix']['ca'], second[key]['matrix']['ca']) for key in shared)


def run_target(config: dict, target: dict, root: Path) -> dict:
    directory = root / 'references' / target['id']
    clouds = {}
    for name, inputs in reference_sets(config, target, root):
        logger.info('%s: predicting %s (%d predictions)', target['id'], name, len(inputs))
        clouds[name] = predict(config, inputs, directory / name)

    series = [list(clouds[name].values()) for name in clouds if name.startswith('depth_')]
    reference = scoring.build_reference(list(clouds['real'].values()), series)
    reference.save(directory)

    described = {name: scoring.trial_score([reference.describe(cloud) for cloud in group.values()],
                                           config['fold_tm'])
                 for name, group in clouds.items()}
    # The seeds the checks share with 'real': i0_s1 is the real MSA at AF3 seed 1.
    real = {f'i{index}_s{seed}': clouds['real'][f's{seed}'] for index, seed in enumerate(AF3_SEEDS)}
    summary = dict(
        id=target['id'],
        predictions=sum(len(group) for group in clouds.values()),
        # False: a3m.py does not read the MSA as AF3 does, AF3 uses the paired MSA, or AF3 is not deterministic.
        original_equals_real=identical(clouds['original'], real),
        lowercase_equals_real=identical(clouds['lowercase'], real),
        unit=reference.unit,
        sets=described,
    )
    write_json(directory / 'summary.json', summary)
    return summary


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(name)s - %(levelname)s - %(message)s')
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--config', required=True)
    args = parser.parse_args(argv)
    config = configuration.load(args.config, to_run=True)
    root = configuration.prepare_run(config)
    stop_signals.install()
    task = os.environ.get('SLURM_ARRAY_TASK_ID')
    targets = config['targets'] if task is None else config['targets'][int(task):int(task) + 1]
    for target in targets:
        if not (root / 'prepare' / target['id'] / 'recovered.json').is_file():
            raise SystemExit(f"No prepared files for {target['id']} in {root / 'prepare'}; run prepare first.")
    try:
        with stop_signals.trial_running():
            for target in targets:
                summary = run_target(config, target, root)
                logger.info(
                    '%s: %d predictions; original equals real: %s; lowercase equals real: %s',
                    summary['id'], summary['predictions'],
                    summary['original_equals_real'], summary['lowercase_equals_real'])
    except stop_signals.ControllerStop as stop:
        logger.error('Stopped: %s. Submit again to resume.', stop)
        raise SystemExit(stop_signals.EXIT_CODE) from stop


if __name__ == '__main__':
    main()
