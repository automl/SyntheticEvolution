"""Stage 1: per target, recover every signal from the real MSA and build its baseline.

    python -m analysis.MSA-Signal-Analyzer.prepare --config <yaml> [--output <directory>]

Writes per target ``<output>/<id>/``:

- ``real.npz``: the real MSA as AF3 reads it,
- ``context.npz``: per column what the signals use (core, secondary structure),
  from the real-MSA model,
- ``baselines/<signal>.npz``: the MSA without that signal (or without all
  signals of a joint space), and the state to put it back,
- ``recovered.json``: the numbers of every signal on the real MSA and on every
  baseline. A baseline that also moves another signal's numbers is not clean.

Needs no GPU. The same config and seed give the same files.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from . import config as configuration
from .a3m import Msa
from .features.analyzer import analyze
from .features.structure import load_prediction
from .signals import SIGNALS


def find_msa(directory: Path, target: str) -> Path:
    for name in (target, target.lower()):
        for suffix in ('_data.json', '_data.json.gz'):
            if (directory / (name + suffix)).is_file():
                return directory / (name + suffix)
    raise FileNotFoundError(f'No {target}_data.json(.gz) in {directory}')


def prepare_target(target: dict, config: dict, output: Path) -> dict:
    name = target['id']
    msa = Msa.from_af3_json(find_msa(config['real_msas'], name))
    if msa.query != target['sequence']:
        raise ValueError(f'{name}: the MSA query is not the target sequence')
    cloud = analyze(load_prediction(config['reference_models'] / f'{name}.cif'))
    if cloud['sequence'] != msa.query:
        raise ValueError(f'{name}: the reference model does not have the target sequence')
    context = {key: cloud['residue'][key] for key in ('core', 'reduced', 'accessibility')}

    directory = output / name
    (directory / 'baselines').mkdir(parents=True, exist_ok=True)
    msa.save(directory / 'real.npz')
    np.savez_compressed(directory / 'context.npz', **context)

    summary = dict(id=name, rows=msa.rows, columns=msa.columns, neff=round(msa.neff(), 1), signals={})
    for signal_name in configuration.spaces(config):
        signal = configuration.signal(config, signal_name)
        baseline, state = signal.remove(msa, context, configuration.rng(config['seed'], name, signal_name))
        np.savez_compressed(directory / 'baselines' / f'{signal_name}.npz',
                            residues=baseline.residues, deletions=baseline.deletions,
                            **{f'state_{key}': value for key, value in state.items()})
        real = {key: spec['real'] for key, spec in signal.PARAMETERS.items()}
        again = signal.inject(baseline, state, real, context, configuration.rng(config['seed'], name, 'check'))
        summary['signals'][signal_name] = dict(
            parameters=signal.PARAMETERS,
            real=signal.recover(msa, context),
            removed=signal.recover(baseline, context),
            # Every signal's numbers on this baseline: only this signal's should move.
            baseline={other: SIGNALS[other].recover(baseline, context) for other in config['signals']},
            real_parameters_give_real_msa=bool(np.array_equal(again.residues, msa.residues)
                                               and np.array_equal(again.deletions, msa.deletions)),
        )
    (directory / 'recovered.json').write_text(json.dumps(summary, indent=2))
    return summary


def load_baseline(directory: Path, signal_name: str):
    """The baseline MSA of a signal and its state, as ``prepare_target`` wrote them."""
    with np.load(directory / 'baselines' / f'{signal_name}.npz') as data:
        state = {key[len('state_'):]: data[key] for key in data.files if key.startswith('state_')}
        return Msa(data['residues'], data['deletions']), state


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--config', required=True)
    parser.add_argument('--output', type=Path, help='default: prepare/ in the run directory of the workspace')
    args = parser.parse_args(argv)
    config = configuration.load(args.config)
    if args.output is None:
        args.output = configuration.prepare_run(config) / 'prepare'
    for target in config['targets']:
        summary = prepare_target(target, config, args.output)
        print(f"{summary['id']}: {summary['rows']} rows, {summary['columns']} columns, Neff {summary['neff']}")
        for name, block in summary['signals'].items():
            exact = 'exact' if block['real_parameters_give_real_msa'] else 'NOT exact'
            print(f'  {name}: round trip {exact}')
            print(f"    real     {json.dumps({k: round(v, 4) for k, v in block['real'].items()})}")
            print(f"    removed  {json.dumps({k: round(v, 4) for k, v in block['removed'].items()})}")


if __name__ == '__main__':
    main()
