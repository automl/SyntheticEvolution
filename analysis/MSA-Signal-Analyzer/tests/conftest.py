"""Shared paths and the module loader (the package folder has a hyphen)."""
import importlib
import json
import sys
import tarfile
import zlib
from pathlib import Path

import numpy as np
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DOCS = ROOT.parent / 'bachelorthesis-docs/experiments'
CASP = DOCS / 'datasets/casp_20'
REAL_MSA = DOCS / 'e1_protein_full_search/e1.4_protein_MSA_analysis/msas/1ubq_data.json.gz'
ARCHIVES = DOCS / 'smoke_tests/s4_protein_tm_scoring/results/trials/default/archives'


def load(name):
    """Import ``analysis.MSA-Signal-Analyzer.<name>``."""
    return importlib.import_module(f'analysis.MSA-Signal-Analyzer.{name}')


def need(path):
    if not path.exists():
        pytest.skip(f'needs {path} from the thesis repo')
    return path


@pytest.fixture(scope='session')
def real_msa():
    return load('a3m').Msa.from_af3_json(need(REAL_MSA))


@pytest.fixture(scope='session')
def small_msa(real_msa):
    """The first 400 rows of the real MSA: fast, and still a real alignment."""
    a3m = load('a3m')
    return a3m.Msa(real_msa.residues[:400].copy(), real_msa.deletions[:400].copy())


def synthetic_msa(sequence, rows=80, seed=0):
    """Mutated copies of a sequence, with gaps and insertions."""
    a3m = load('a3m')
    rng = np.random.default_rng(seed)
    residues = np.tile(np.frombuffer(sequence.encode(), dtype=np.uint8), (rows, 1))
    letters = np.frombuffer((a3m.AMINO_ACIDS + '-').encode(), dtype=np.uint8)
    changed = rng.random(residues.shape) < 0.3
    changed[0] = False
    residues[changed] = rng.choice(letters, size=changed.sum())
    deletions = (rng.random(residues.shape) < 0.02) * rng.integers(1, 6, residues.shape)
    deletions[0] = 0
    # Through text, so the rows are the ones AF3 would keep.
    return a3m.Msa.from_a3m(a3m.Msa(residues, deletions.astype(np.uint16)).to_a3m())


class FakeAF3:
    """Stands in for ``hpo.pipeline.trial.run_af3``: copies one of three real predictions.

    Which one depends on the MSA as AF3 reads it and on the seed, so the same
    input gives the same structure and a changed MSA usually another one.
    """
    PROTEIN = 'rna_00002'

    def __init__(self):
        self.sources = [need(ARCHIVES.parents[1] / trial / 'archives' / f'{self.PROTEIN}.tar.gz')
                        for trial in ('default', 'deep', 'nomsa')]
        with tarfile.open(self.sources[0]) as tar:
            self.model = tar.extractfile(f'{self.PROTEIN}_model.cif').read()
        self.predictions = 0

    def __call__(self, af3_inputs, output, log_path, config):
        a3m = load('a3m')
        for name, path in af3_inputs.items():
            data = json.loads(Path(path).read_text())
            msa = a3m.Msa.from_a3m(data['sequences'][0]['protein']['unpairedMsa'])
            key = zlib.crc32(msa.residues.tobytes() + msa.deletions.tobytes()) + data['modelSeeds'][0]
            folder = Path(output) / name
            with tarfile.open(self.sources[key % len(self.sources)]) as tar:
                for member in tar.getmembers():
                    target = folder / member.name.replace(self.PROTEIN, name)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(tar.extractfile(member).read())
            with open(log_path, 'a') as log:
                log.write(f'Done processing fold input {name}.\n')
            self.predictions += 1


@pytest.fixture(scope='session')
def world(tmp_path_factory):
    """A small finished run up to the references: one target, two signals and their joint space, AF3 replaced."""
    directory = tmp_path_factory.mktemp('world')
    fake = FakeAF3()
    (directory / 'models').mkdir()
    (directory / 'models/p2.cif').write_bytes(fake.model)
    sequence = load('features.structure').load_model(directory / 'models/p2.cif').sequence
    msa = synthetic_msa(sequence)
    (directory / 'msas').mkdir()
    (directory / 'msas/p2_data.json').write_text(json.dumps(
        dict(sequences=[dict(protein=dict(sequence=sequence, unpairedMsa=msa.to_a3m(filler='g')))])))
    (directory / 'targets.csv').write_text(f'id,sequence\np2,{sequence}\n')
    (directory / 'workspace').mkdir()
    config = dict(
        run_name='world', workspace_path=str(directory / 'workspace'),
        targets=str(directory / 'targets.csv'), signals=['class_tolerance', 'deletions'],
        real_msas=str(directory / 'msas'), reference_models=str(directory / 'models'), seed=42,
        module='none', model_dir=str(directory / 'models'), af3_timeout_seconds=60,
        controller=dict(count=2, partition='gpu-single', cpus=4, memory='20G', gres='gpu:A100:1', time='01:00:00'),
        controller_python=sys.executable,
        storage=dict(scratch=str(directory / 'scratch')),
        references=dict(seeds=3, depths=1),
        explore=dict(chunk=4, initial_per_parameter=1, budget_per_parameter=2, refit_every=5),
        joint=[dict(deletions=['mean_scale'], class_tolerance=['hydrophobic_fidelity'])],
    )
    (directory / 'config.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
    patch = pytest.MonkeyPatch()
    patch.setattr('hpo.pipeline.trial.run_af3', fake)
    load('prepare').main(['--config', str(directory / 'config.yaml')])
    load('run_references').main(['--config', str(directory / 'config.yaml')])
    yield dict(directory=directory, config=directory / 'config.yaml', fake=fake,
               root=directory / 'workspace/shs_hpo/world', msa=msa)
    patch.undo()
