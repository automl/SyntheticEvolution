"""SHS generator internals, imported in-process: requests, pair map, pair probabilities, sampling.

The generator's command-line contract is in ``test_generator_cli.py``.
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'SHS-Generator-RNA'))
from generator_config import MutationParameters, apply_profile, split_parameters  # noqa: E402
from pair_map import build_pair_map, feature_rates, rate_features, reshape_rates  # noqa: E402
import shs_generator  # noqa: E402
from shs_generator import MsaGenerator, load_request, parse_args  # noqa: E402

ROW = dict(id='example', sequence='ACGU', pairs=[[0, 3]])
# Distinct WC / wobble / mismatch values catch swapped or misplaced entries.
PAIR_PROBS = dict(pair_wc_prob=.6, pair_wobble_prob=.25)
EXPECTED_ROWS = {
    'A': dict(A=.4 / 3, C=.4 / 3, G=.4 / 3, U=.6),
    'C': dict(A=.4 / 3, C=.4 / 3, G=.6, U=.4 / 3),
    'G': dict(A=.2, C=.45, G=.2, U=.15),
    'U': dict(A=.45, C=.2, G=.15, U=.2),
}


def request(tmp_path, row, parameters=None):
    """Write a generator request as the trial does and load it."""
    path = tmp_path / 'request.json'
    path.write_text(json.dumps(dict(**row, task_name='test', parameters=parameters or {},
                                    shs_seed=42, af3_seed=42)))
    return load_request(path)


def mock_rng(generator, random=0, choice='A', choices=('C',)):
    """Fix only the random draws; the real mutation decisions and weights run."""
    generator.rng = Mock()
    generator.rng.random.return_value = random
    generator.rng.choice.return_value = choice
    generator.rng.choices.return_value = list(choices)
    return generator.rng


# ---- Requests and pair map --------------------------------------------------

def test_pairs_only_request_uses_full_interactions_and_default_rates(tmp_path):
    _, _, pairs, parameters = request(tmp_path, ROW)
    assert pairs.interaction(0, 3) == 1
    assert pairs.mutation_rate(0) == .2
    matrix = parameters.pair_mutation_probabilities()
    assert matrix['A'] == dict(A=0, C=0, G=0, U=1)
    assert matrix['G'] == dict(A=0, C=.75, G=0, U=.25)
    assert matrix['C'] == dict(A=0, C=0, G=1, U=0)
    assert matrix['U'] == dict(A=.75, C=0, G=.25, U=0)


def test_weighted_interactions_and_absolute_rates_override_parameters(tmp_path):
    row = dict(ROW, pairs=[[0, 3]], interactions=[[0, 3, .2], [1, 2, 0]], mutation_rates=[0, .3, .5, 1])
    _, _, pairs, _ = request(tmp_path, row, dict(mutation_rate_paired=.8, mutation_rate_unpaired=.9))
    assert (pairs.interaction(0, 3), pairs.interaction(1, 2)) == (.2, 0)
    assert [pairs.mutation_rate(i) for i in range(4)] == [0, .3, .5, 1]


def test_empty_interactions_mean_no_mutation_pairs(tmp_path):
    _, _, pairs, _ = request(tmp_path, dict(ROW, interactions=[]))
    assert pairs.unique_pairs == []


@pytest.mark.parametrize('overrides', [
    dict(interactions=[[0, 4, .2]]), dict(interactions=[[0, 3, -1]]),
    dict(mutation_rates=[]), dict(mutation_rates=[.1, .2, .3, 2]),
    dict(pairs=[[0, 5]], interactions=[]),
])
def test_request_is_validated_independently_of_the_csv_reader(tmp_path, overrides):
    with pytest.raises(ValueError):
        request(tmp_path, dict(ROW, **overrides))


def test_request_execution_records_effective_parameters(tmp_path, monkeypatch):
    request(tmp_path, dict(ROW, interactions=[[0, 3, .2]], mutation_rates=[0, 1, 0, 1]),
            dict(N=3, pair_wc_prob=.4))
    monkeypatch.setitem(sys.modules, 'json_generator', SimpleNamespace(
        build_input_json=lambda sequence, msa, **kwargs: dict(sequence=sequence, msa=msa, **kwargs)))
    data = shs_generator.prepare_af3_json(parse_args(['--request-json', str(tmp_path / 'request.json')]))
    assert len(data['msa']) == 3
    effective = json.loads((tmp_path / 'shs_effective_parameters.json').read_text())
    assert effective['mutation_rates'] == [0, 1, 0, 1]
    assert effective['parameters']['pair_wc_prob'] == .4
    assert effective['pair_mutation_probabilities']['A']['C'] == pytest.approx(.2)


# ---- Pair probabilities -----------------------------------------------------

def test_pair_probabilities_split_wc_wobble_and_mismatches():
    parameters, _, _ = split_parameters(PAIR_PROBS)
    matrix = parameters.pair_mutation_probabilities()
    assert set(matrix) == set('ACGU')
    for base in 'ACGU':
        assert matrix[base] == pytest.approx(EXPECTED_ROWS[base])
        assert sum(matrix[base].values()) == pytest.approx(1)


def test_default_pair_probabilities_match_the_former_default_weights():
    matrix = MutationParameters().pair_mutation_probabilities()
    assert matrix == dict(A=dict(A=0, C=0, G=0, U=1), C=dict(A=0, C=0, G=1, U=0),
                          G=dict(A=0, C=.75, G=0, U=.25), U=dict(A=.75, C=0, G=.25, U=0))


@pytest.mark.parametrize('wobble', [0, .5, 1])
def test_zero_wc_prob_gives_only_mismatches(wobble):
    matrix = MutationParameters(pair_wc_prob=0, pair_wobble_prob=wobble).pair_mutation_probabilities()
    assert matrix['A'] == pytest.approx(dict(A=1 / 3, C=1 / 3, G=1 / 3, U=0))
    assert matrix['G'] == pytest.approx(dict(A=.5, C=0, G=.5, U=0))


def test_full_wobble_prob_replaces_wc_for_g_and_u_partners_only():
    matrix = MutationParameters(pair_wc_prob=1, pair_wobble_prob=1).pair_mutation_probabilities()
    assert matrix['G'] == dict(A=0, C=0, G=0, U=1)
    assert matrix['U'] == dict(A=0, C=0, G=1, U=0)
    assert matrix['A'] == dict(A=0, C=0, G=0, U=1)


@pytest.mark.parametrize('name', ['pair_wc_prob', 'pair_wobble_prob'])
@pytest.mark.parametrize('value', [-.1, 1.1, True, float('nan'), float('inf'), '0.5'])
def test_invalid_pair_probability_is_rejected(name, value):
    with pytest.raises(ValueError):
        MutationParameters(**{name: value})


def test_former_pair_weights_are_unknown_parameters():
    with pytest.raises(ValueError, match='Unknown generator parameters'):
        split_parameters(dict(pair_weight_A_U=1))


def test_cli_accepts_the_pair_probabilities():
    args = parse_args(['--rna-seq', 'ACGU', '--structure', '....',
                       '--pair-wc-prob', '.7', '--pair-wobble-prob', '.1'])
    assert (args.pair_wc_prob, args.pair_wobble_prob) == (.7, .1)


# ---- Sampling ---------------------------------------------------------------

@pytest.mark.parametrize('partner', 'ACGU')
def test_sampling_uses_the_partner_row_and_excludes_the_current_base(partner):
    expected = {base: p + .00001 for base, p in EXPECTED_ROWS[partner].items() if base != 'G'}
    generator = MsaGenerator(MutationParameters(**PAIR_PROBS))
    rng = mock_rng(generator)
    result = generator.mutate_wc('G', np.array(['U']), np.array([partner]),
                                 np.array([1.]), np.array([1.]), 1., False)
    candidates, sampling_weights = rng.choices.call_args.args
    assert dict(zip(candidates, sampling_weights)) == pytest.approx(expected)
    assert 'G' not in candidates
    assert result == 'C'


def test_sampling_combines_partner_strengths():
    generator = MsaGenerator(MutationParameters())
    rng = mock_rng(generator, choices=('U',))
    generator.mutate_wc('C', np.array(['G', 'U']), np.array(['A', 'G']),
                        np.array([.2, .8]), np.array([1., 1.]), 1., False)
    candidates, weights = rng.choices.call_args.args
    # A contributes .2 to U; G contributes .8*.25 to U. C is excluded.
    assert dict(zip(candidates, weights)) == pytest.approx(dict(A=.00001, G=.00001, U=.40001))


def test_zero_mutation_rate_samples_no_replacement():
    generator = MsaGenerator(MutationParameters())
    rng = mock_rng(generator, random=.5)
    assert generator.mutate_wc('G', np.array(['A']), np.array(['A']),
                               np.array([1.]), np.array([1.]), 0., False) == 'G'
    rng.choices.assert_not_called()


@pytest.mark.parametrize('approach', ['watson_crick', 'watson_crick_cov'])
def test_generate_uses_the_configured_pair_probabilities(approach):
    no_indels = {f'{region}_{kind}_prob': 0 for region in ('stem', 'loop')
                 for kind in ('single_insertion', 'long_insertion', 'single_deletion')}
    parameters = MutationParameters(
        N=2, pair_mutation_approach=approach, pair_wc_prob=0,
        stem_pair_deletion_prob=0, loop_long_deletion_prob=0, **no_indels,
    )
    generator = MsaGenerator(parameters)
    rng = mock_rng(generator, random=.25)
    rng.choice.side_effect = lambda candidates: candidates[0]
    rng.choices.side_effect = lambda candidates, weights: [candidates[int(np.argmax(weights))]]
    pairs = build_pair_map('AG', [[0, 1]], mutation_rates=[0, 1])
    # pair_wc_prob=0: the WC partner U of A gets no weight, mismatches tie, first wins.
    assert generator.generate('AG', pairs) == ['AG', 'AA']
    rng.choices.assert_called_once()


# Profile settings: the per-column rates are what AF3 reads an MSA through, so both ways of
# shaping them are checked here. See bachelor_thesis/experiments/profile_hpo/search_space.md.

HAIRPIN_SEQ = 'GGGAAACCC'
HAIRPIN_STRUCT = '(((...)))'


def rates(pair_map):
    return np.array([pair_map.mutation_rate(i) for i in range(pair_map.size)])


def test_rate_features_mark_pairing_span_and_hairpins():
    features = rate_features(HAIRPIN_SEQ, build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT))
    assert list(features['paired']) == [1, 1, 1, 0, 0, 0, 1, 1, 1]
    assert list(features['hairpin']) == [0, 0, 0, 1, 1, 1, 0, 0, 0]
    assert list(features['internal']) == [0] * 9
    assert list(features['noncan']) == [0] * 9
    assert features['span'] == pytest.approx(np.array([8, 6, 4, 0, 0, 0, 4, 6, 8]) / 8)


def test_a_position_that_pairs_only_non_canonically_is_not_paired():
    seq = 'GGCAAAGCC'  # the innermost pair of the helix is C-G... but 2-6 is C-G, 1-7 G-C
    pair_map = build_pair_map(seq, [[0, 8], [1, 7], [2, 6], [3, 5]])  # 3-5 is A-A
    features = rate_features(seq, pair_map)
    assert list(features['paired']) == [1, 1, 1, 0, 0, 0, 1, 1, 1]
    assert list(features['noncan']) == [0, 0, 0, 1, 0, 1, 0, 0, 0]
    assert list(features['hairpin']) == [0, 0, 0, 1, 1, 1, 0, 0, 0]


def test_a_bulge_is_internal_and_an_unpaired_end_is_the_baseline():
    seq = 'GGAGGAAACCCCAA'
    #      ((.((...))))..  position 2 is bulged out of the helix, 12-13 are a 3' tail
    pair_map = build_pair_map(seq, [[0, 11], [1, 10], [3, 9], [4, 8]])
    features = rate_features(seq, pair_map)
    assert list(features['hairpin']) == [0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0]
    assert list(features['internal']) == [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    assert list(features['paired']) == [1, 1, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 0, 0]


def test_a_junction_strand_counts_as_internal_too():
    seq = 'GGAACCAGGAACCAA'
    #      ((..))((..))... the strand between two helices has flanks that do not pair
    pair_map = build_pair_map(seq, [[0, 5], [1, 4], [7, 12], [8, 11]])
    features = rate_features(seq, pair_map)
    assert list(features['internal']) == [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    assert list(features['hairpin']) == [0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0]


def test_rate_features_need_a_sequence_of_the_pair_maps_length():
    with pytest.raises(ValueError, match='does not match'):
        rate_features('ACGU', build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT))


def test_feature_rates_without_weights_are_flat_at_the_target_mean():
    built = feature_rates(build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT), HAIRPIN_SEQ, {}, 0.12)
    assert rates(built) == pytest.approx([0.12] * 9)


def test_feature_rates_order_the_positions_by_the_weighted_features():
    pair_map = build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT)
    built = rates(feature_rates(pair_map, HAIRPIN_SEQ, {'paired': -1.5, 'span': -2.0}, 0.16))
    assert built.mean() == pytest.approx(0.16)
    assert max(built[:3].max(), built[6:].max()) < built[3:6].min()  # paired more conserved
    assert built[0] < built[1] < built[2]  # the longest-range pair is the most conserved


def test_an_unknown_rate_feature_is_rejected():
    with pytest.raises(ValueError, match='Unknown rate features'):
        feature_rates(build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT), HAIRPIN_SEQ, {'multiplet': 1.0})


def test_a_common_factor_on_the_weights_is_a_gamma_on_the_profile():
    """Why rate_gamma is not searched next to the weights: it is the same dimension."""
    pair_map = build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT)
    weights = {'paired': -0.8, 'span': -1.2, 'hairpin': 0.5}
    once = feature_rates(pair_map, HAIRPIN_SEQ, weights, 0.1)
    twice = feature_rates(pair_map, HAIRPIN_SEQ, {k: 2.5 * v for k, v in weights.items()}, 0.1)
    assert rates(twice) == pytest.approx(rates(reshape_rates(once, 0.1, rate_gamma=2.5)))


def test_the_paired_weight_is_the_log_of_a_paired_rate_scale():
    """Why rate_paired_scale is not searched next to the weights: it is the same dimension."""
    pair_map = build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT, 0.2, 0.2)
    built = feature_rates(pair_map, HAIRPIN_SEQ, {'paired': float(np.log(0.4))}, 0.1)
    assert rates(built) == pytest.approx(rates(reshape_rates(pair_map, 0.1, rate_paired_scale=0.4)))


def test_extreme_weights_stay_inside_the_probability_range():
    pair_map = build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT)
    built = rates(feature_rates(pair_map, HAIRPIN_SEQ, {'paired': -20.0}, 0.9))
    assert built.min() >= 0 and built.max() <= 1
    assert built[3:6] == pytest.approx([1.0] * 3)  # the unpaired columns take what they can


def test_reshape_rates_scales_sharpens_and_class_scales_the_given_rates():
    pair_map = build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT, 0.1, 0.3)
    scaled = rates(reshape_rates(pair_map, rate_mean=0.2))
    assert scaled.mean() == pytest.approx(0.2)
    assert scaled[0] / scaled[3] == pytest.approx(0.1 / 0.3)  # the shape is unchanged
    sharp = rates(reshape_rates(pair_map, rate_mean=0.2, rate_gamma=2.0))
    assert sharp[0] / sharp[3] == pytest.approx((0.1 / 0.3) ** 2)


def test_neutral_profile_settings_leave_the_rates_untouched():
    pair_map = build_pair_map(HAIRPIN_SEQ, HAIRPIN_STRUCT, 0.1, 0.3)
    assert reshape_rates(pair_map) is pair_map
    assert rates(apply_profile(pair_map, HAIRPIN_SEQ, MutationParameters())) == pytest.approx(
        rates(pair_map))


@pytest.mark.parametrize('overrides, message', [
    (dict(rate_model='predicted'), 'rate_model must be one of'),
    (dict(rate_w_paired=25.0), r'rate_w_paired must be a number in \[-20, 20\]'),
    (dict(rate_w_noncan='low'), r'rate_w_noncan must be a number in \[-20, 20\]'),
    (dict(rate_w_span=float('nan')), r'rate_w_span must be a number in \[-20, 20\]'),
])
def test_invalid_rate_model_settings_are_rejected(overrides, message):
    with pytest.raises(ValueError, match=message):
        MutationParameters(**overrides)


def test_a_request_can_build_the_profile_from_the_structure(tmp_path):
    """The searched model ignores a supplied profile: no natural alignment reaches it."""
    row = dict(id='example', sequence=HAIRPIN_SEQ, pairs=[[0, 8], [1, 7], [2, 6]],
               mutation_rates=[0.9, 0.1] * 4 + [0.5])
    parameters = dict(rate_model='features', rate_mean=0.2, rate_w_paired=-1.0)
    _, sequence, pair_map, _ = request(tmp_path, row, parameters)
    built = rates(pair_map)
    assert sequence == HAIRPIN_SEQ
    assert built.mean() == pytest.approx(0.2)
    assert len(set(np.round(built[:3], 9))) == 1  # the supplied rates no longer show
    assert built[0] < built[3]
