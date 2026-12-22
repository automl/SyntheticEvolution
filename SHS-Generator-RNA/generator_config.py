"""Generator defaults and validation of global mutation settings.

MutationParameters holds global algorithm settings. PairMap is the ONLY source
of per-position mutation rates; paired/unpaired rates are used when building it.
This module performs no file I/O and does not depend on argparse or the pipeline.
"""
from dataclasses import dataclass, fields
from numbers import Integral, Real
from typing import Optional
# Re-export existing helpers for compatibility with older callers.
from pair_map import (
    build_pair_map, feature_rates, probability, rate_features, reshape_rates, validate_sequence,
    RATE_FEATURES, DEFAULT_MUTATION_RATE_PAIRED, DEFAULT_MUTATION_RATE_UNPAIRED,
)

APPROACHES = ('watson_crick', 'covariance', 'watson_crick_cov', 'original', 'none')
RATE_MODELS = ('given', 'features')
WATSON_CRICK = {'A': 'U', 'C': 'G', 'G': 'C', 'U': 'A'}
WOBBLE = {'G': 'U', 'U': 'G'}


def validate_seed(seed, name='seed', allow_none=True):
    if seed is None and allow_none:
        return
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ValueError(f'{name} must be a nonnegative integer')


@dataclass(frozen=True)
class MutationParameters:
    """Global generation settings; N includes the unchanged query row.

    Defaults match the existing generator. Per-position rates live in PairMap.
    The existing minimum long insertion/deletion length of 2 is retained.
    """
    N: int = 20
    pair_mutation_approach: str = 'watson_crick_cov'
    stem_single_insertion_prob: float = 0.05
    stem_long_insertion_prob: float = 0.01
    stem_single_deletion_prob: float = 0.01
    stem_pair_deletion_prob: float = 0.01
    loop_single_insertion_prob: float = 0.1
    loop_single_deletion_prob: float = 0.1
    loop_long_insertion_prob: float = 0.02
    loop_long_deletion_prob: float = 0.02
    wobble_prob: float = 0.1
    loop_max_insertion_fraction: float = 0.1
    loop_max_deletion_fraction: float = 0.1
    stem_max_insertion_fraction: float = 0.1

    # Replacement base for a mutated pair member, given its (mutated) partner
    # (watson_crick and watson_crick_cov only). With pair_wc_prob the new base
    # pairs canonically with the partner, otherwise it is a mismatch (uniform over
    # the non-canonical bases). For G and U partners, a canonical replacement is
    # the G-U wobble with pair_wobble_prob and Watson-Crick otherwise. The defaults
    # give the former default (pure WC for A/C partners, 3:1 WC:wobble for G/U).
    pair_wc_prob: float = 1.0
    pair_wobble_prob: float = 0.25

    # Profile settings. AF3 reads an MSA mainly through the per-column profile, so these
    # reshape the per-position rates (see pair_map.reshape_rates) instead of adding more
    # mutation machinery. rate_mean None keeps the mean of the supplied rates; the two
    # others are neutral at 1.0, so old configs are unaffected.
    #
    # rate_model 'given' reshapes the rates the PairMap already holds (a supplied profile,
    # or the paired/unpaired scalars) with rate_gamma and rate_paired_scale. 'features'
    # ignores those two and builds the profile from the structure instead, with one weight
    # per feature of pair_map.rate_features; the weights are meant to be searched, which is
    # how a profile is shaped without a predictor fitted to natural alignments.
    rate_mean: Optional[float] = None
    rate_gamma: float = 1.0
    rate_paired_scale: float = 1.0
    rate_model: str = 'given'
    rate_w_paired: float = 0.0
    rate_w_noncan: float = 0.0
    rate_w_span: float = 0.0
    rate_w_hairpin: float = 0.0
    rate_w_internal: float = 0.0
    # Substitution spectrum: relative weight of the transition (A<->G, C<->U) against each
    # of the two transversions. Natural RNA MSAs have a transition share of 0.52
    # (kappa 2.2), every synthetic arm measured so far 0.34 (kappa 1.0, uniform).
    kappa: float = 1.0
    # End truncation. Natural MSAs are 13.8 % gap cells with 99 % of them at the ends,
    # while the loop deletions make the opposite shape; the gap share per column is part
    # of the profile channel. Length is geometric with mean trunc_len_mean * L, at most L/2.
    trunc5_prob: float = 0.0
    trunc3_prob: float = 0.0
    trunc_len_mean: float = 0.0

    def rate_weights(self):
        """The rate model's weights, keyed as pair_map.rate_features names them."""
        return {name: getattr(self, f'rate_w_{name}') for name in RATE_FEATURES}

    def pair_mutation_probabilities(self):
        """Partner base -> probability of each replacement base.

        These are the sampling preferences, not final MSA frequencies: the current
        base is excluded when sampling, and multiplets mix several partner rows.
        """
        wc, wobble = self.pair_wc_prob, self.pair_wobble_prob
        matrix = {}
        for partner in 'ACGU':
            canonical = {WATSON_CRICK[partner]: wc}
            if partner in WOBBLE:
                canonical = {WATSON_CRICK[partner]: wc * (1 - wobble), WOBBLE[partner]: wc * wobble}
            mismatches = [base for base in 'ACGU' if base not in canonical]
            matrix[partner] = {base: canonical.get(base, (1 - wc) / len(mismatches)) for base in 'ACGU'}
        return matrix

    def __post_init__(self):
        if isinstance(self.N, bool) or not isinstance(self.N, Integral) or self.N < 1:
            raise ValueError('N must be an integer >= 1')
        if self.pair_mutation_approach not in APPROACHES:
            raise ValueError(f'Unknown pair_mutation_approach: {self.pair_mutation_approach}')
        if self.rate_mean is not None:
            probability(self.rate_mean, 'rate_mean')
        for name in ('rate_gamma', 'rate_paired_scale', 'kappa'):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, Real) or not 0 < value <= 20:
                raise ValueError(f'{name} must be a number in (0, 20]')
        if self.rate_model not in RATE_MODELS:
            raise ValueError(f'rate_model must be one of {list(RATE_MODELS)}')
        for name in RATE_FEATURES:
            value = getattr(self, f'rate_w_{name}')
            if isinstance(value, bool) or not isinstance(value, Real) or not -20 <= value <= 20:
                raise ValueError(f'rate_w_{name} must be a number in [-20, 20]')
        exempt = {'N', 'pair_mutation_approach', 'rate_mean', 'rate_gamma', 'rate_paired_scale',
                  'kappa', 'rate_model'} | {f'rate_w_{name}' for name in RATE_FEATURES}
        for field in fields(self):
            if field.name not in exempt:
                probability(getattr(self, field.name), field.name)


def apply_profile(pair_map, sequence, parameters):
    """The per-position rates the parameters ask for: reshaped, or built from the structure."""
    if parameters.rate_model == 'features':
        return feature_rates(pair_map, sequence, parameters.rate_weights(), parameters.rate_mean)
    return reshape_rates(pair_map, parameters.rate_mean, parameters.rate_gamma,
                         parameters.rate_paired_scale)


def split_parameters(values):
    """Split a request's parameter dict into algorithm settings and structure rates.

    Missing values receive defaults; unknown keys fail. This is shared by the CLI
    and notebook, so request JSON need not expose internal dataclass organization.
    """
    if not isinstance(values, dict):
        raise ValueError('parameters must be a JSON object')
    values = dict(values)
    paired = probability(values.pop('mutation_rate_paired', DEFAULT_MUTATION_RATE_PAIRED), 'mutation_rate_paired')
    unpaired = probability(values.pop('mutation_rate_unpaired', DEFAULT_MUTATION_RATE_UNPAIRED), 'mutation_rate_unpaired')
    unknown = set(values) - {f.name for f in fields(MutationParameters)}
    if unknown:
        raise ValueError(f'Unknown generator parameters: {sorted(unknown)}')
    return MutationParameters(**values), paired, unpaired
