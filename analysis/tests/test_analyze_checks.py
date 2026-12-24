"""analyze_checks on a tiny check export with hand-computed values."""
import csv
import json
import math

import pytest

from analysis import analyze_checks
from analysis.analyze_checks import analyze

TRAIN = dict(id='a', sequence='ACGU', pairs=[[0, 3]])
HELDOUT = dict(id='b', sequence='GGCC', pairs=[[0, 3], [1, 2]])


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


@pytest.fixture
def exports(tmp_path):
    hpo = tmp_path / 'results'
    write(hpo / 'run_metadata.json', dict(dataset=[TRAIN]))
    (hpo / 'summary').mkdir()
    (hpo / 'summary' / 'full.csv').write_text(
        'id,objective_to_minimize,state\n7,0.2,success\n8,1.0,crashed\n')

    checks = tmp_path / 'checks' / 'results'
    write(checks / 'run_metadata.json', dict(dataset=[TRAIN, HELDOUT]))
    trials = [
        dict(name='c7_hpo', check='reproduction', base=7),
        dict(name='c7_s1', check='seed', base=7),
        dict(name='c7_s2', check='seed', base=7),
        dict(name='nomsa_s1', check='baseline'),
        dict(name='nomsa_s2', check='baseline'),  # failed: no result
        dict(name='nomsa_s3', check='baseline'),
        dict(name='c7_shuffled_s1', check='control', control='shuffled_columns', base=7),
        dict(name='c7_shuffled_s2', check='control', control='shuffled_columns', base=7),
    ]
    write(checks / 'manifest.json', dict(trials=trials))
    # (loss of a, prediction of a, loss of b, prediction of b) per trial
    values = {
        'c7_hpo': (0.25, [[0, 3]], 0.0, [[0, 3], [1, 2]]),
        'c7_s1': (0.0, [[0, 3]], 0.5, [[0, 3]]),
        'c7_s2': (0.5, [], 0.25, [[1, 2]]),
        'nomsa_s1': (1.0, [], 1.0, []),
        'nomsa_s3': (1.0, [], 0.5, [[0, 3]]),  # DSSR failed on a
        'c7_shuffled_s1': (1.0, [], 1.0, []),
        'c7_shuffled_s2': (0.75, [], 1.0, []),
    }
    for name, (loss_a, pred_a, loss_b, pred_b) in values.items():
        write(checks / 'trials' / name / 'trial_result.json', dict(
            loss=(loss_a + loss_b) / 2, shs_seed=int(name[-1]) if name[-1].isdigit() else 9, af3_seed=1,
            scores=[dict(id='a', loss=loss_a, target_pairs=TRAIN['pairs'], predicted_pairs=pred_a),
                    dict(id='b', loss=loss_b, target_pairs=HELDOUT['pairs'], predicted_pairs=pred_b)]))
    result = json.loads((checks / 'trials' / 'nomsa_s3' / 'trial_result.json').read_text())
    result['scores'][0]['error'] = 'CalledProcessError: dssr exit 1'
    write(checks / 'trials' / 'nomsa_s3' / 'trial_result.json', result)
    return checks, hpo


def read(path):
    with path.open(newline='') as stream:
        return {row.get('group', '') + row.get('rna_id', ''): row for row in csv.DictReader(stream)}


def test_summary_splits_train_and_heldout_and_compares_with_hpo(exports, tmp_path, caplog):
    checks, hpo = exports
    output = tmp_path / 'checks' / 'analysis'
    output.mkdir()
    summary = {row['group']: row for row in analyze(checks, hpo, output)}
    c7 = summary['c7']
    assert (c7['hpo_loss'], c7['reproduction_train'], c7['seeds']) == (0.2, 0.25, 2)
    assert c7['reproduction_diff'] == pytest.approx(0.05)
    assert (c7['train_mean'], c7['heldout_mean']) == (0.25, 0.375)
    assert c7['train_sd'] == pytest.approx(math.sqrt(0.125))
    baseline = summary['no MSA']
    assert math.isnan(baseline['hpo_loss'])
    # The failed RNA counts with loss 1.0.
    assert (baseline['seeds'], baseline['train_mean'], baseline['heldout_mean']) == (2, 1.0, 0.75)
    assert 'nomsa_s2 has no result' in caplog.text
    # A control is its own group, not part of its config's seed statistics.
    control = summary['c7 shuffled']
    assert (control['seeds'], control['train_mean'], control['heldout_mean']) == (2, 0.875, 1.0)
    assert math.isnan(control['hpo_loss'])
    # Paired by seed: train (1.0 - 0.0, 0.75 - 0.5), held-out (1.0 - 0.5, 1.0 - 0.25).
    assert (control['gap_to_config_train'], control['gap_to_config_heldout']) == (0.625, 0.625)
    assert math.isnan(c7['gap_to_config_train']) and math.isnan(baseline['gap_to_config_train'])

    stability = read(output / 'stability.csv')
    # Seeds only: a: {(0,3)} vs {} -> 0; b: {(0,3)} vs {(1,2)} -> 0.
    assert (stability['c7a']['split'], float(stability['c7a']['pairwise_f1'])) == ('train', 0.0)
    assert stability['c7b']['split'] == 'heldout'
    # a: only one prediction left (the other seed failed): nothing to compare.
    assert stability['no MSAa']['pairwise_f1'] == 'nan'
    assert stability['no MSAa']['loss_mean'] == '1.0'
    predictions = (output / 'predictions.txt').read_text().splitlines()
    # Names are padded to the longest trial name (c7_shuffled_s1).
    assert predictions[:4] == ['a (train)', '  sequence        ACGU', '  target          (..)',
                               '  c7_hpo          (..)  loss 0.250']
    assert '  nomsa_s1        ....  loss 1.000' in predictions
    assert '  nomsa_s3        (scoring failed)  loss 1.000  [CalledProcessError: dssr exit 1]' in predictions
    assert sorted(path.name for path in output.iterdir()) == [
        'per_rna_loss.png', 'predictions.txt', 'seed_spread.png', 'stability.csv', 'stability.png', 'summary.csv', 'trials.csv']


def test_an_rna_id_with_another_sequence_than_in_the_hpo_dataset_is_an_error(exports, tmp_path):
    checks, hpo = exports
    write(hpo / 'run_metadata.json', dict(dataset=[dict(TRAIN, sequence='AAAA')]))
    with pytest.raises(ValueError, match='another sequence'):
        analyze(checks, hpo, tmp_path)


def test_real_msa_models_place_the_best_config_between_no_msa_and_the_real_msa(exports, tmp_path, monkeypatch):
    checks, hpo = exports
    models = tmp_path / 'models'
    monkeypatch.setattr(analyze_checks, 'score_models',
                        lambda results, path: ('tm', dict(a=0.25, b=0.5)) if path == models else None)
    analyze(checks, hpo, tmp_path, models)
    with (tmp_path / 'real_msa.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    assert [(row['rna_id'], row['split'], row['config']) for row in rows] == [
        ('mean', 'train', 'c7'), ('a', 'train', 'c7'), ('mean', 'heldout', 'c7'), ('b', 'heldout', 'c7')]
    train, a, heldout, b = ({key: float(value) for key, value in row.items()
                             if key not in ('rna_id', 'split', 'config')} for row in rows)
    # New seeds only (not c7_hpo, not the control); the failed baseline RNA counts with loss 1.0.
    assert (a['seeds'], a['no_msa_mean'], a['config_mean'], a['config_min'], a['config_max'], a['real_msa']) == (
        2, 1.0, 0.25, 0.0, 0.5, 0.25)
    assert (b['no_msa_mean'], b['no_msa_min'], b['no_msa_max'], b['config_mean'], b['real_msa']) == (
        0.75, 0.5, 1.0, 0.375, 0.5)
    # (no MSA - config) / (no MSA - real MSA): (1 - 0.25) / (1 - 0.25) and (0.75 - 0.375) / (0.75 - 0.5).
    assert (train['gap_closed'], heldout['gap_closed']) == (1.0, 1.5)
    assert math.isnan(a['gap_closed']) and math.isnan(b['gap_closed'])
    assert (tmp_path / 'real_msa.png').stat().st_size > 0


def test_real_msa_models_need_a_structure_objective(exports, tmp_path):
    checks, _ = exports
    write(checks / 'run_metadata.json', dict(dataset=[TRAIN, HELDOUT], config=dict(scoring_objective='f1')))
    with pytest.raises(ValueError, match='tm or lddt'):
        analyze_checks.score_models(checks, tmp_path)
