"""The YAML config of a run: which targets, which signals, where the inputs are."""
from __future__ import annotations

import csv
import hashlib
import json
import re
import zlib
from pathlib import Path

import numpy as np
import yaml

from hpo.pipeline.run import check_existing_run, get_workspace_path, repo_path, write_json

from .signals import SIGNALS, Joint

REQUIRED = ('run_name', 'targets', 'signals', 'real_msas', 'reference_models', 'seed')
# Needed by the stages that predict (references, exploration).
REQUIRED_TO_RUN = ('module', 'model_dir', 'af3_timeout_seconds', 'controller', 'controller_python')
DEFAULTS = dict(
    fold_tm=0.5,                # TM-score against the reference below which the fold counts as lost
    keep_predictions='all',     # 'all': AF3's whole output; 'cloud': top model, summary and feature cloud
    references=dict(
        seeds=10,               # real-MSA predictions for the noise unit
        depths=8,               # points of the depth series
    ),
    explore=dict(
        chunk=10,               # trials per visit of a problem
        initial_per_parameter=10,   # space-filling start; times the dimensions of a space, rounded
        budget_per_parameter=30,    # trials per problem; times the dimensions (a fraction gives a short test run)
        refit_every=25,         # finished trials between two fits of the surrogate settings
    ),
)


def load(path, to_run: bool = False) -> dict:
    """Read and check a config. Paths are resolved from the repository root.

    ``targets`` becomes the rows of the targets CSV (``id``, ``sequence``, ...).
    ``joint`` (a list of mappings signal -> its free parameters, as
    ``derive_groups`` writes them) becomes name -> mapping.
    ``real_msas`` is a directory with one AF3 ``<id>_data.json`` (or ``.gz``)
    per target, ``reference_models`` one with the real-MSA model ``<id>.cif``.
    ``to_run`` also asks for the settings of the stages that predict.
    """
    with open(repo_path(path)) as stream:
        config = yaml.safe_load(stream)
    missing = [key for key in REQUIRED + (REQUIRED_TO_RUN if to_run else ()) if key not in config]
    if missing:
        raise ValueError(f'{path} lacks: {", ".join(missing)}')
    if to_run:
        missing = [key for key in ('partition', 'cpus', 'memory', 'gres', 'time') if key not in config['controller']]
        if missing:
            raise ValueError(f'{path}: controller lacks: {", ".join(missing)}')
    unknown = [name for name in config['signals'] if name not in SIGNALS]
    if unknown:
        raise ValueError(f'Unknown signals {unknown}; available: {sorted(SIGNALS)}')
    # A joint space is a signal of its own, named after its parts: 'a+b'.
    joint = {}
    for kept in config.get('joint') or []:
        unknown = [name for name in kept if name not in SIGNALS] + [
            f'{name}.{key}' for name, keys in kept.items() if name in SIGNALS
            for key in keys if key not in SIGNALS[name].PARAMETERS]
        if unknown or '+'.join(kept) in joint:
            raise ValueError(f'joint: unknown or repeated: {unknown or list(kept)}')
        joint['+'.join(kept)] = kept
    config['joint'] = joint
    for key, default in DEFAULTS.items():
        given = config.get(key)
        config[key] = {**default, **(given or {})} if isinstance(default, dict) else (default if given is None else given)
    if config['keep_predictions'] not in ('all', 'cloud'):
        raise ValueError("keep_predictions must be 'all' or 'cloud'")
    for key in ('targets', 'real_msas', 'reference_models', 'model_dir'):
        if key in config:
            config[key] = repo_path(config[key])
    with open(config['targets'], newline='') as stream:
        config['targets'] = list(csv.DictReader(stream))
    if not config['targets']:
        raise ValueError(f'{path}: the targets file holds no target')
    return config


def run_root(config: dict):
    """The run directory in the workspace, ``<workspace>/shs_hpo/<run_name>/`` as for HPO runs."""
    return get_workspace_path(config)


# Settings that do not change results; everything else is part of the fingerprint.
NOT_SCIENTIFIC = ('controller', 'controller_python', 'af3_timeout_seconds', 'storage', 'failures',
                  'workspace_name', 'workspace_path', 'keep_predictions',
                  # Signals and joint spaces can be added to a run; each problem has its own directory.
                  'signals', 'joint')
PACKAGE = Path(__file__).resolve().parent


def fingerprint(config: dict) -> str:
    """Identity of a run: its scientific settings, its targets and the shared code.

    The signal modules are left out, so a signal can be added to a run.
    """
    code = {str(path.relative_to(PACKAGE)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(PACKAGE.rglob('*.py'))
            if 'tests' not in path.parts and not re.match(r's\d\d_', path.name)}
    scientific = {key: value for key, value in config.items() if key not in NOT_SCIENTIFIC}
    scientific['explore'] = {key: value for key, value in config['explore'].items() if key != 'chunk'}
    return hashlib.sha256(json.dumps([scientific, code], sort_keys=True, default=str).encode()).hexdigest()


def prepare_run(config: dict):
    """Create or verify the run directory; returns it. A changed fingerprint needs a new run_name."""
    root = run_root(config)
    root.mkdir(parents=True, exist_ok=True)
    identity = fingerprint(config)
    if not check_existing_run(root, identity):
        write_json(root / 'run_metadata.json', json.loads(json.dumps(
            dict(fingerprint=identity, config=config), default=str)))
    return root


def problems(config: dict) -> list:
    """(target id, signal or joint space) of every problem, in a fixed order."""
    return [(target['id'], signal) for target in config['targets'] for signal in spaces(config)]


def signal(config: dict, name: str):
    """The module of a signal, or the joint space of that name."""
    return SIGNALS[name] if name in SIGNALS else Joint(config['joint'][name])


def spaces(config: dict) -> list:
    """The names of all spaces of a run: the signals, then the joint spaces."""
    return list(config['signals']) + list(config['joint'])


def rng(seed: int, *parts) -> np.random.Generator:
    """A generator that depends on the run seed and on what it is used for."""
    return np.random.default_rng([seed] + [zlib.crc32(str(part).encode()) for part in parts])
