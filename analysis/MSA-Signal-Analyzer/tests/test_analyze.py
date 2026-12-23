"""The local analysis and the grouping, on a made-up export (no AF3, no NePS)."""
import csv
import json

import numpy as np
import pytest

from conftest import load

analyze = load('analyze')
derive_groups = load('derive_groups')
signals = load('signals')
NAMES = load('features.categories').NAMES
PARAMETERS = signals.SIGNALS['deletions'].PARAMETERS


def trial(rng, target, index):
    """A made-up response. On every target 'loops' follows mean_scale and the fold is lost
    beyond mean_scale 6.4; only on t1 'termini' follows variance_scale."""
    parameters = {name: float(rng.uniform(spec['lower'], spec['upper'])) for name, spec in PARAMETERS.items()}
    parameters['rows'] = int(np.exp(rng.uniform(np.log(8), np.log(800))))
    mean = {name: float(rng.normal(0, 0.3)) for name in NAMES}
    mean['loops'] += 1.5 * parameters['mean_scale']
    if target == 't1':
        mean['termini'] += 1.2 * parameters['variance_scale']
    mean['ensemble'] = None
    runs = [dict(
        injection=i,
        realized=dict(
            deletions=dict(mean_length=0.01 * parameters['mean_scale']),
            # 'follower' is another signal whose number follows position_fraction; 'bystander' does not move.
            follower=dict(value=parameters['position_fraction'] + float(rng.normal(0, 0.01))),
            bystander=dict(value=0.3 + float(rng.normal(0, 0.01)))),
        # The helix at 4-12 loses its first turn as variance_scale grows; the strand does not care.
        elements=[['H', 3, 12, 3 + int(parameters['variance_scale'] / 3), 12, 0.9],
                  ['E', 20, 25, 20, 25, float(rng.uniform(0.8, 0.9))]],
        # The radius grows with the loops; the count is noise.
        whole=dict(radius=10 + mean['loops'] + float(rng.normal(0, 0.1)), count=int(rng.integers(0, 50))),
    ) for i in range(3)]
    tm = 0.95 - 0.07 * parameters['mean_scale'] + float(rng.normal(0, 0.01))
    return dict(problem=f'{target}__deletions', trial_id=str(index), parameters=parameters, tm=tm, fold=tm >= 0.5,
                mean=mean, spread={name: 0.4 for name in NAMES}, runs=runs)


def confirm_point(rng, target, index, value):
    """A point of the confirm stage on the line of mean_scale; on t3 the effect is not there."""
    point = trial(rng, target, f'mean_scale_{index}')
    point['mean']['loops'] = float(rng.normal(0, 0.3)) + (0.0 if target == 't3' else 1.5 * value)
    point['tm'], point['fold'], point['runs'] = 0.9, True, point['runs'] * 3
    return point


@pytest.fixture(scope='module')
def results(tmp_path_factory):
    directory = tmp_path_factory.mktemp('export')
    rng = np.random.default_rng(3)
    (directory / 'run_metadata.json').write_text(json.dumps(dict(config=dict(fold_tm=0.5))))
    for target in ('t1', 't2', 't3'):
        (directory / 'prepare' / target).mkdir(parents=True)
        (directory / 'prepare' / target / 'recovered.json').write_text(json.dumps(
            dict(rows=800, signals=dict(deletions=dict(parameters=PARAMETERS)))))
        problem = directory / 'problems' / f'{target}__deletions'
        problem.mkdir(parents=True)
        (problem / 'trials.jsonl').write_text(
            '\n'.join(json.dumps(trial(rng, target, index)) for index in range(90)) + '\n')
    (directory / 'problems/t4__deletions').mkdir()      # a problem that has not run yet
    analyze.main([str(directory)])
    derive_groups.main([str(directory)])
    return directory


@pytest.fixture(scope='module')
def confirmed(results):
    """The same export after the confirm stage: the listed points of mean_scale, measured."""
    listed = json.loads((results / 'analysis/confirm.json').read_text())
    rng = np.random.default_rng(5)
    for target in ('t1', 't2', 't3'):
        points = [point for point in listed[f'{target}__deletions'] if point['name'].startswith('mean_scale_')]
        (results / 'problems' / f'{target}__deletions' / 'confirm.jsonl').write_text(''.join(
            json.dumps(confirm_point(rng, target, index, point['parameters']['mean_scale'])) + '\n'
            for index, point in enumerate(points)))
    analyze.main([str(results), '--no-figures'])
    return results


def table(path):
    with open(path, newline='') as stream:
        return list(csv.DictReader(stream))


def test_effects_find_the_parameter_behind_a_category(results):
    effects = {(row['target'], row['parameter'], row['category']): row for row in table(results / 'analysis/effects.csv')}
    assert len(effects) == 3 * 4 * 10          # targets x parameters (without rows) x categories with values
    strong = effects['t2', 'mean_scale', 'loops']
    # 1.5 noise units per unit of mean_scale, over the range where the fold is preserved (up to about 6.4).
    assert strong['passes'] == 'True' and float(strong['effect']) == pytest.approx(1.5 * 6.4, rel=0.25)
    assert strong['direction'] == '1' and float(strong['relevance']) > 0.5
    assert float(strong['fold_lost_from']) == pytest.approx(6.4, abs=0.8)
    assert effects['t2', 'row_fraction', 'loops']['passes'] == 'False'
    assert effects['t2', 'row_fraction', 'loops']['fold_lost_from'] == ''      # the fold holds along this parameter
    assert effects['t1', 'variance_scale', 'termini']['passes'] == 'True'
    assert effects['t2', 'variance_scale', 'termini']['passes'] == 'False'


def test_claims_count_the_targets(results):
    claims = {(row['parameter'], row['category']): row for row in table(results / 'analysis/claims.csv')}
    assert claims['mean_scale', 'loops']['claim'] == 'controls' and claims['mean_scale', 'loops']['passing'] == '3'
    assert claims['variance_scale', 'termini']['claim'] == 'protein-specific'
    assert claims['variance_scale', 'termini']['passing_targets'] == 't1'
    assert claims['row_fraction', 'core_packing']['claim'] == 'not shown'
    assert {row['claim'] for row in claims.values()} == {'controls', 'protein-specific', 'not shown'}


def test_figures_are_written(results):
    for name in ('t1__deletions.png', 'overview.png'):
        assert (results / 'analysis' / name).stat().st_size > 20000


def test_groups_follow_the_realized_parameters(results):
    found = json.loads((results / 'analysis/groups.json').read_text())
    hit = found['moves']['deletions']['follower']
    assert hit['number'] == 'value' and hit['parameter'] == 'position_fraction' and hit['rho'] > 0.9
    assert found['moves']['deletions']['bystander'] is None
    assert found['groups'] == [['deletions', 'follower']]
    # The joint space keeps what passed in the separate runs ('follower' has no run here).
    assert list(found['joint'][0]) == ['deletions', 'follower']
    assert set(found['joint'][0]['deletions']) == {'mean_scale', 'variance_scale'} and found['joint'][0]['follower'] == []


def test_a_joint_space_keeps_at_most_ten_parameters_and_one_per_signal():
    effects = [dict(signal=signal, parameter=f'p{index}', effect=str(10 * weight - index), passes='True')
               for signal, weight in (('a', 3), ('b', 2)) for index in range(8)]
    effects += [dict(signal='c', parameter='only', effect='0.1', passes='False'),
                dict(signal='c', parameter='weaker', effect='0.05', passes='False'),
                dict(signal='a', parameter='rows', effect='99', passes='True')]
    kept = derive_groups.kept_parameters(['a', 'b', 'c'], effects)
    assert sum(map(len, kept.values())) == 10 and kept['c'] == ['only']
    assert kept['a'] == [f'p{index}' for index in range(8)] and kept['b'] == ['p0']


def test_depth_alone_does_not_count_as_one_signal_moving_another():
    rng = np.random.default_rng(0)
    rows = np.exp(rng.uniform(2, 7, 200))
    parameter = rows * rng.uniform(0.8, 1.2, 200)          # happens to follow the depth
    number = np.log(rows) + rng.normal(0, 0.05, 200)       # depends on the depth only
    assert abs(derive_groups.partial_rank_correlation(parameter, number, rows)) < 0.2
    assert derive_groups.partial_rank_correlation(parameter, parameter * 2, rows) > 0.99
    assert derive_groups.partial_rank_correlation(parameter, np.ones(200), rows) == 0


def test_joint_spaces_grow_from_pairs_to_the_whole_group():
    assert derive_groups.joint_spaces(['a', 'b', 'c']) == [['a', 'b'], ['a', 'c'], ['b', 'c'], ['a', 'b', 'c']]
    moves = dict(a=dict(b=dict(rho=0.9), c=None), b=dict(a=None, c=None), c=dict(a=None, b=None), d=dict(e=dict(rho=1)))
    assert derive_groups.groups(moves) == [('a', 'b'), ('d', 'e')]


def test_realized_numbers_follow_their_parameter(results):
    rows = {(row['problem'], row['parameter'], row['number']): float(row['rho'])
            for row in table(results / 'analysis/realized.csv')}
    assert rows['t1__deletions', 'mean_scale', 'mean_length'] > 0.99
    assert abs(rows['t1__deletions', 'row_fraction', 'mean_length']) < 0.3


def test_the_element_behind_an_effect_is_named(results):
    rows = [row for row in table(results / 'analysis/elements.csv') if row['problem'] == 't2__deletions']
    assert {(row['parameter'], row['element'], row['measure']) for row in rows} == {('variance_scale', 'H4-12', 'start')}
    assert float(rows[0]['rho']) > 0.9 and float(rows[0]['low']) < 1 < float(rows[0]['high'])


def test_features_that_move_together_are_one_bundle(results):
    pairs = {(row['first'], row['second']) for row in table(results / 'analysis/bundles.csv')
             if row['problem'] == 't2__deletions'}
    assert pairs == {('loops', 'radius')}


def test_confirm_lists_points_along_every_line_that_passed(results):
    listed = json.loads((results / 'analysis/confirm.json').read_text())
    points = listed['t2__deletions']
    assert [point['name'] for point in points] == [f'mean_scale_{index}' for index in range(5)]
    values = [point['parameters']['mean_scale'] for point in points]
    # Along the line only this parameter moves, the MSA keeps its full depth, and the fold holds.
    assert values == sorted(values) and values[0] == 0 and 5.5 < values[-1] < 7.2
    assert all(point['parameters']['rows'] == 800 and point['parameters']['row_fraction'] == 1.0 for point in points)
    assert {point['name'].rsplit('_', 1)[0] for point in listed['t1__deletions']} == {'mean_scale', 'variance_scale'}


def test_measured_points_confirm_or_reject_a_claim(confirmed):
    effects = {(row['target'], row['parameter'], row['category']): row for row in table(confirmed / 'analysis/effects.csv')}
    assert effects['t1', 'mean_scale', 'loops']['confirmed'] == 'True'
    assert effects['t3', 'mean_scale', 'loops']['confirmed'] == 'False'
    assert effects['t1', 'variance_scale', 'termini']['confirmed'] == ''        # not measured
    claims = {(row['parameter'], row['category']): row for row in table(confirmed / 'analysis/claims.csv')}
    assert claims['mean_scale', 'loops']['passing'] == '3' and claims['mean_scale', 'loops']['confirmed'] == '2'
