"""Noise unit, quality pattern and the number a trial reports."""
import numpy as np
import pytest

from conftest import load

scoring = load('scoring')
categories = load('features.categories')
NAMES = categories.NAMES


def run(tm=0.9, **e):
    return dict(tm=tm, e={name: e.get(name, 0.0) for name in NAMES})


def test_no_response_scores_one_and_a_clear_response_scores_low():
    quiet = scoring.trial_score([run(), run(), run()], fold_tm=0.5)
    assert quiet['score'] == pytest.approx(1.0) and quiet['fold'] and quiet['snr'] == 0
    # Ten noise units in every specific category, identical in all three predictions.
    loud = scoring.trial_score([run(**{name: 10.0 for name in NAMES[1:]})] * 3, fold_tm=0.5)
    assert loud['snr'] == pytest.approx(10.0)
    assert loud['score'] == pytest.approx(1 - 10 / 11)


def test_a_response_counts_against_the_spread_between_the_predictions():
    steady = scoring.trial_score([run(loops=6.0), run(loops=6.0), run(loops=6.0)], fold_tm=0.5)
    noisy = scoring.trial_score([run(loops=0.0), run(loops=6.0), run(loops=12.0)], fold_tm=0.5)
    assert steady['snr_by_category']['loops'] == pytest.approx(6.0)
    assert noisy['snr_by_category']['loops'] == pytest.approx(1.0)      # mean 6 over a spread of 6
    assert noisy['score'] > steady['score']
    # A spread below one noise unit counts as one: three equal predictions are not infinitely sure.
    assert steady['spread']['loops'] == 0


def test_a_lost_fold_scores_one_whatever_the_response():
    lost = scoring.trial_score([run(tm=0.3, loops=50.0)] * 3, fold_tm=0.5)
    assert lost['score'] == 1.0 and not lost['fold'] and lost['snr'] > 0


def test_the_global_category_is_not_part_of_the_score():
    result = scoring.trial_score([run(**{'global': 30.0})] * 3, fold_tm=0.5)
    assert result['snr'] == 0 and result['mean']['global'] == 30.0


def test_missing_categories_are_left_out():
    result = scoring.trial_score([run(ensemble=float('nan'), loops=9.0)] * 3, fold_tm=0.5)
    assert result['mean']['ensemble'] is None
    assert result['snr'] == pytest.approx(9.0 / 9)     # nine specific categories remain


def test_reference_from_the_world(world):
    reference = scoring.Reference.load(world['root'] / 'references/p2')
    assert len(reference.clouds) == 3
    assert set(reference.unit) == set(NAMES) and set(reference.curves) == set(NAMES[1:])
    for name, (mean, sd) in reference.unit.items():
        assert sd >= scoring.FLOOR[name] and np.isfinite(mean)
    # The curves run through the reference predictions at (0, 0) and through the depth series.
    for x, y in reference.curves.values():
        assert 0.0 in x and len(x) == len(y) == 2 and x == sorted(x)
    described = reference.describe(reference.clouds[0])
    assert set(described) == {'tm', 'raw', 'z', 'e'} and described['e']['global'] == described['z']['global']


def test_the_noise_unit_needs_three_predictions(world):
    reference = scoring.Reference.load(world['root'] / 'references/p2')
    with pytest.raises(ValueError, match='at least three'):
        scoring.noise_unit(reference.clouds[:2])
