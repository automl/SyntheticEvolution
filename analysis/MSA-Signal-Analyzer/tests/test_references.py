"""Stage 2 with AF3 replaced: the reference sets, the checks and resuming."""
import json

from conftest import load

run_references = load('run_references')
trial = load('trial')


def test_depths_are_spread_on_a_log_scale_below_the_full_msa():
    series = run_references.depths(16000, 8)
    assert len(series) == 8 and series[0] == 8 and series == sorted(series) and series[-1] < 16000
    ratios = [b / a for a, b in zip(series, series[1:])]
    assert max(ratios) / min(ratios) < 1.1                 # the same factor from one depth to the next
    assert run_references.depths(80, 1) == [8]
    assert run_references.depths(5, 3) == []               # never the full MSA itself


def test_every_reference_set_is_predicted_and_described(world):
    directory = world['root'] / 'references/p2'
    summary = json.loads((directory / 'summary.json').read_text())
    expected = {'real', 'original', 'lowercase', 'query_only', 'column_shuffle', 'depth_8',
                'baseline_deletions', 'sanity_deletions', 'baseline_class_tolerance', 'sanity_class_tolerance',
                'baseline_deletions+class_tolerance', 'sanity_deletions+class_tolerance'}
    assert set(summary['sets']) == expected
    assert all((directory / name / trial.ARCHIVE).is_file() for name in expected)
    # 3 real + 3 original + 3 lowercase + 3 query only + 9 shuffled + 3 spaces x (3 + 3) + 9 at one depth
    assert summary['predictions'] == 48
    # The MSA text as AF3 searched it, and other lowercase letters, are the same input.
    assert summary['original_equals_real'] and summary['lowercase_equals_real']
    # Both signals are exact, so their sanity runs are the real MSA.
    real = trial.read_clouds(directory / 'real' / trial.ARCHIVE)
    for signal in ('deletions', 'class_tolerance', 'deletions+class_tolerance'):
        sanity = trial.read_clouds(directory / f'sanity_{signal}' / trial.ARCHIVE)
        assert run_references.identical(sanity, {f'i{i}_s{s}': real[f's{s}'] for i, s in enumerate((1, 2, 3))})


def test_running_again_predicts_nothing(world):
    before = world['fake'].predictions
    run_references.main(['--config', str(world['config'])])
    assert world['fake'].predictions == before
