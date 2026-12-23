"""Stage 1 end to end on a small made-up MSA and a real AF3 model."""
import csv
import json

import numpy as np
import pytest
import yaml

from conftest import CASP, load, need, synthetic_msa

a3m = load('a3m')
configuration = load('config')
prepare = load('prepare')
signals = load('signals')
structure = load('features.structure')


@pytest.fixture
def run(tmp_path):
    """A config with one target: the T1132-D1 model and 80 mutated copies of its sequence."""
    model = need(CASP / 'real_msa/models/T1132-D1.cif')
    sequence = structure.load_model(model).sequence
    msa = synthetic_msa(sequence)

    (tmp_path / 'msas').mkdir()
    (tmp_path / 'msas/T1132-D1_data.json').write_text(json.dumps(
        dict(sequences=[dict(protein=dict(sequence=sequence, unpairedMsa=msa.to_a3m()))])))
    with open(tmp_path / 'targets.csv', 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=['id', 'sequence'])
        writer.writeheader()
        writer.writerow(dict(id='T1132-D1', sequence=sequence))
    config = dict(run_name='test', targets=str(tmp_path / 'targets.csv'), signals=sorted(signals.SIGNALS),
                  real_msas=str(tmp_path / 'msas'), reference_models=str(model.parent), seed=42)
    (tmp_path / 'config.yaml').write_text(yaml.safe_dump(config))
    return tmp_path, msa


def test_prepare_writes_baselines_that_can_be_put_back(run):
    directory, msa = run
    config = configuration.load(directory / 'config.yaml')
    prepare.main(['--config', str(directory / 'config.yaml'), '--output', str(directory / 'out')])
    target = directory / 'out/T1132-D1'

    real = a3m.Msa.load(target / 'real.npz')
    assert real.rows == msa.rows and real.query == msa.query
    with np.load(target / 'context.npz') as context:
        context = dict(context)
    assert context['core'].shape == (real.columns,) and context['core'].dtype == bool

    summary = json.loads((target / 'recovered.json').read_text())
    assert summary['rows'] == real.rows and summary['neff'] > 1
    # The two cleanest removals leave each other's numbers alone.
    for name, other in (('deletions', 'class_tolerance'), ('class_tolerance', 'deletions')):
        assert summary['signals'][name]['baseline'][other] == pytest.approx(summary['signals'][other]['real'])
    for name, signal in signals.SIGNALS.items():
        block = summary['signals'][name]
        assert block['real_parameters_give_real_msa']
        assert block['real'] == pytest.approx(signal.recover(real, context))
        # Every signal's numbers on this baseline are logged; that shows what a removal takes along.
        assert set(block['baseline']) == set(signals.SIGNALS)
        assert block['baseline'][name] == block['removed']
        # The stored baseline and state give the real MSA back.
        baseline, state = prepare.load_baseline(target, name)
        parameters = {key: spec['real'] for key, spec in signal.PARAMETERS.items()}
        again = signal.inject(baseline, state, parameters, context, np.random.default_rng(0))
        assert np.array_equal(again.residues, real.residues)
        assert np.array_equal(again.deletions, real.deletions)


def test_the_same_config_gives_the_same_baselines(run):
    directory, _ = run
    for output in ('a', 'b'):
        prepare.main(['--config', str(directory / 'config.yaml'), '--output', str(directory / output)])
    first, _ = prepare.load_baseline(directory / 'a/T1132-D1', 'class_tolerance')
    second, _ = prepare.load_baseline(directory / 'b/T1132-D1', 'class_tolerance')
    assert np.array_equal(first.residues, second.residues)


def test_config_rejects_unknown_signals_and_missing_keys(run):
    directory, _ = run
    config = yaml.safe_load((directory / 'config.yaml').read_text())
    (directory / 'bad.yaml').write_text(yaml.safe_dump(dict(config, signals=['telepathy'])))
    with pytest.raises(ValueError, match='Unknown signals'):
        configuration.load(directory / 'bad.yaml')
    del config['seed']
    (directory / 'bad.yaml').write_text(yaml.safe_dump(config))
    with pytest.raises(ValueError, match='lacks: seed'):
        configuration.load(directory / 'bad.yaml')
