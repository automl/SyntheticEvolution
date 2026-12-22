"""Normalized RNA base-pair mapping and multiplet derivation."""
import logging
import math
from numbers import Integral, Real
from dataclasses import dataclass, field
from typing import Any, Dict, List
import numpy as np
from collections import deque
from functools import cached_property

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)


@dataclass
class PairMap:
    """Unified representation for secondary structure of rna. Including mutation rates
    
    Attributes:
        pairs_mat (N, N): matrix for every combination of possible pairs.
            Main diagonal: mutation rate for each position
            Off diagonal: Interaction strength for each combination of two positions. 
                Interpreted differently for differently by different mutation approaches.
            The matrix is mirrored along the main diagonal.

    """
    def __init__(self, pairs_mat: np.ndarray):
        self._pairs_mat = pairs_mat.copy()
        self._pairs_mat.flags.writeable = False
        self._direct_partners_cache: Dict[int, List[int]] = {
            i : [j for j, val in enumerate(self._pairs_mat[i]) if j != i and val > 0]
            for i in range(self._pairs_mat.shape[0])
        }
        self._partners_cache: Dict[int, List[int]] = {
            i: sorted(self._compute_partners(i))
            for i in range(self._pairs_mat.shape[0])
        }

    @classmethod
    def from_interactions(cls, size: int, pairs: list[tuple[int, int, float]], mutation_rates: list[int]):
        pairs_mat = np.zeros((size, size))
        for i, j, val in pairs:
            if i >= size or j >= size or i < 0 or j < 0:
                logging.warning("Skipping invalid pair %s for seq of length %s.", (i, j, val), size)
                continue
            if i == j:
                logging.warning("Self pairs found in pairs at position %s.", i)
                continue
            if pairs_mat[i][j] != 0:
                logging.warning("Tried to reassign interaction strength for pair %s. Using last provided value.", (i, j))
            if val <= 0 or val > 1:
                logging.warning("Interaction strength for pair %s is %s, using %s instead.", (i, j), val, min(max(0.00001, val), 1))
                val = min(max(0.00001, val), 1)
            pairs_mat[i][j] = val
            pairs_mat[j][i] = val
        if len(mutation_rates) > size:
            logging.warning("Provided too many mutation rates (%s). Using the first (%s)", len(mutation_rates), size)
        if len(mutation_rates) < size:
            logging.error("Not enough mutation rates provided for sequence with size %s.", size)
            raise ValueError()
        for i in range(size):
            val = mutation_rates[i]
            if val < 0 or val > 1:
                logging.warning("Mutation rate at position %s is %s, using %s instead.", i, val, min(max(0, val), 1))
                val = min(max(0, val), 1)
            pairs_mat[i][i] = val
        return cls(pairs_mat = pairs_mat)
        
    @classmethod
    def from_raw(cls, raw: Any, size: int, mutation_rate_paired: int, 
                mutation_rate_unpaired: int, interaction_strength: float = 1) -> "PairMap":
        """
        Input formats:
            Datatype | [Example]
            str      | "((((...))<..))>"
            dict     | "{0: 1, 1: 0}"
            list     | "[[0, 1], [5, 2]]" or "[(0, 1), (5, 2)]"
            tuple    | "([0, 1], [5, 2])" or "((0, 1), (5, 2))"
        """
        if isinstance(raw, str):
            pairs, mutation_rates = PairMap._interactions_from_dotbracket(raw, mutation_rate_paired, mutation_rate_unpaired, interaction_strength)
        elif isinstance(raw, (dict, list, tuple)):
            pairs, mutation_rates = PairMap._interactions_from_iterable(size, raw, mutation_rate_paired, mutation_rate_unpaired, interaction_strength)
        else:
            logging.error("Unknown pair format: %s", type(raw))
            # try the iterable method anyway, maybe it works idk. This is fine as all safety checks are performed later in cls.from_interactions
            pairs, mutation_rates = PairMap._interactions_from_iterable(size, raw, mutation_rate_paired, mutation_rate_unpaired, interaction_strength)
        return cls.from_interactions(size, pairs, mutation_rates)


    @staticmethod
    def _interactions_from_dotbracket(dotbracket: str, mutation_rate_paired: float, mutation_rate_unpaired: float, 
                                       interaction_strength: float) -> tuple[list[tuple[int, int, float]], list[int]]:
        openers = {'(': ')', '[': ']', '{': '}', '<': '>'}
        close_to_open = {c: o for o, c in openers.items()}
        stacks: Dict[str, list] = {o: [] for o in openers}

        pairs: List[tuple[int, int, float]] = []
        mutation_rates: list[int] = []

        for i, char in enumerate(dotbracket):
            if char in openers:
                stacks[char].append(i)
                mutation_rates.append(mutation_rate_paired)
            elif char in close_to_open:
                o = close_to_open[char]
                if not stacks[o]:
                    logging.error("Unbalanced structure at position %d", i)
                    continue
                j = stacks[o].pop()
                pairs.append((j, i, interaction_strength))
                mutation_rates.append(mutation_rate_paired)
            else:
                mutation_rates.append(mutation_rate_unpaired)
        return pairs, mutation_rates

    @staticmethod
    def _interactions_from_iterable(size: int, pairs: dict, mutation_rate_paired: float, mutation_rate_unpaired: float, 
                                    interaction_strength: float) -> tuple[list[tuple[int, int, float]], list[int]]:
        unique_pairs: set[tuple[int, int]] = set()
        is_paired: set[int] = set()
        mutation_rates: list[int] = []

        if isinstance(pairs, dict):
            items = pairs.items()
        items = [(item[0], item[1]) for item in pairs]

        for a, b in items:
            a, b = int(a), int(b)
            if a == b:
                continue
            unique_pairs.add((a, b) if a < b else (b, a))
            is_paired.add(a)
            is_paired.add(b)

        for i in range(size):
            mutation_rates.append(mutation_rate_paired if i in is_paired else mutation_rate_unpaired)

        if len(pairs) < 1 or len(pairs[0]) <= 2:
            return [(a, b, interaction_strength) for a, b in unique_pairs], mutation_rates

        interactions = {
            (min(x:=int(elem[0]), y:=int(elem[1])), max(x, y)) : float(elem[2])
            for elem in pairs
        }
        return [(a, b, interactions[(a, b)]) for a, b in unique_pairs], mutation_rates

    def _compute_partners(self, i: int) -> set[int]:
        partners = set()
        queue = deque([i])
        while queue:
            j = queue.popleft()
            if j not in partners:
                partners.add(j)
                queue.extend(self.direct_partners(j))
        partners.remove(i)
        return partners

    @property
    def size(self) -> int:
        return self._pairs_mat.shape[0]

    def direct_partners(self, i: int) -> List[int]:
        return self._direct_partners_cache.get(i, [])

    def partners(self, i: int) -> List[int]:
        return self._partners_cache.get(i, [])

    def is_multiplet_member(self, i: int):
        return len(self.partners(i)) > 1

    def is_multiplet_anchor(self, i: int) -> bool:
        return self.is_multiplet_member(i) and i < min(self.partners(i))

    def is_unpaired(self, i: int) -> bool:
        return len(self.partners(i)) == 0

    def is_basic_pair(self, i: int) -> bool:
        return len(self.partners(i)) == 1

    def is_paired(self, i: int) -> bool:
        return len(self.partners(i)) >= 1

    def is_pair(self, i: int, j: int) -> bool:
        return self._pairs_mat[i][j] > 0

    def interaction(self, i: int, j: int) -> float:
        return self._pairs_mat[i][j]

    def mutation_rate(self, i: int) -> float:
        return self._pairs_mat[i][i]

    def with_rates(self, rates) -> "PairMap":
        """A copy with new per-position mutation rates; the interactions are unchanged."""
        size = self._pairs_mat.shape[0]
        if len(rates) != size:
            raise ValueError(f'Need {size} mutation rates, got {len(rates)}')
        pairs_mat = self._pairs_mat.copy()
        np.fill_diagonal(pairs_mat, [probability(float(r), f'mutation rate {i}')
                                     for i, r in enumerate(rates)])
        return PairMap(pairs_mat)

    @cached_property
    def multiplets(self) -> dict[int, list[int]]:
        multiplets:  dict[int, list[int]] = dict()
        for i in range(self._pairs_mat.shape[0]):
            partners = self.partners(i)
            if len(partners) <= 1:
                continue
            if not (i in multiplets or partners[0] in multiplets):
                multiplets[i] = partners
        return multiplets

    @cached_property
    def pairs(self) -> List[tuple[int, int]]:
        i_indices, j_indices = np.where((self._pairs_mat > 0) & (np.eye(self._pairs_mat.shape[0], dtype=bool) == False))
        return list(zip(i_indices, j_indices))

    @cached_property
    def basic_pairs(self) -> List[tuple[int, int]]:
        pairs = set()
        for i in range(self._pairs_mat.shape[0]):
            partners = self.partners(i)
            if len(partners) == 1:
                pairs.add((min(i, partners[0]), max(i, partners[0])))
        return sorted(pairs)

    @cached_property
    def unique_pairs(self) -> set:
        i, j = np.where(np.triu(self._pairs_mat, k=1) > 0)
        return list(zip(i, j))




# Strict raw-input construction used by the generator and request reader.

DEFAULT_MUTATION_RATE_PAIRED = 0.2
DEFAULT_MUTATION_RATE_UNPAIRED = 0.2

def probability(value, name):
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value) or not 0 <= value <= 1:
        raise ValueError(f'{name} must be a finite number between 0 and 1')
    return float(value)


def reshape_rates(pair_map: PairMap, rate_mean=None, rate_gamma=1.0, rate_paired_scale=1.0) -> PairMap:
    """Rescale, sharpen and class-scale the per-position mutation rates of a PairMap.

    The rates are the generator's profile: AF3 reads an MSA mainly through the per-column
    profile, so these three settings are what an HPO can move once the shape of the profile
    comes from a predictor (bachelor_thesis/references/msa_statistics_af3).

    shape = r / mean(r)                   mean 1; a flat vector stays flat
    shape = shape ** rate_gamma           > 1 sharpens (conserved columns get more conserved)
    shape = shape * rate_paired_scale     on paired positions only
    r     = shape * rate_mean / mean(shape), clipped into [0, 1] and re-scaled, because
            clipping at 1 would otherwise lower the realised mean

    Returns the PairMap unchanged for the neutral settings, so existing runs are unaffected.
    """
    if rate_mean is None and rate_gamma == 1.0 and rate_paired_scale == 1.0:
        return pair_map
    size = pair_map.size
    rates = np.array([pair_map.mutation_rate(i) for i in range(size)], float)
    mean = float(rates.mean())
    shape = np.ones(size) if mean <= 0 else rates / mean
    if rate_gamma != 1.0:
        shape = shape ** rate_gamma
    if rate_paired_scale != 1.0:
        paired = np.array([pair_map.is_paired(i) for i in range(size)])
        shape = np.where(paired, shape * rate_paired_scale, shape)
    target = mean if rate_mean is None else float(rate_mean)
    return _scaled(pair_map, shape, target)


def _scaled(pair_map: PairMap, shape: np.ndarray, target: float) -> PairMap:
    """A copy whose rates are the nonnegative shape vector scaled to mean `target`.

    Clipping into [0, 1] would otherwise lower the realised mean, so the scale is
    reapplied until the mean is the target or the clipping leaves no room.
    """
    size = pair_map.size
    if target <= 0 or float(shape.mean()) <= 0:
        return pair_map.with_rates(np.full(size, max(target, 0.0)))
    new = np.clip(shape * (target / float(shape.mean())), 0.0, 1.0)
    for _ in range(50):
        current = float(new.mean())
        if current <= 0 or abs(current - target) <= 1e-6 * max(target, 1e-6):
            break
        new = np.clip(new * (target / current), 0.0, 1.0)
    return pair_map.with_rates(new)


# The searched rate model. The per-position rate is built from the structure alone, so no
# natural alignment is needed to shape the profile: the weights are HPO dimensions, fitted
# against the run's own objective rather than against a natural per-column load.
RATE_FEATURES = ('paired', 'noncan', 'span', 'hairpin', 'internal')
CANONICAL = {'AU', 'UA', 'GC', 'CG', 'GU', 'UG'}


def canonical_partners(sequence: str, pair_map: PairMap) -> Dict[int, List[int]]:
    """Direct partners whose two bases form a Watson-Crick or wobble pair."""
    sequence = sequence.upper()
    return {i: [j for j in pair_map.direct_partners(i) if sequence[i] + sequence[j] in CANONICAL]
            for i in range(pair_map.size)}


def loop_classes(size: int, partners: Dict[int, List[int]]) -> np.ndarray:
    """Per position: 'stem' when it pairs, else the loop type the nesting of the pairs gives.

    hairpin  the unpaired stretch is closed by one pair, i.e. its two flanks pair with
             each other
    internal its two flanks pair, but not with each other: a bulge, an internal loop or a
             junction strand
    ext      an unpaired end, flanked by a pair on at most one side

    Ported from bachelor_thesis/references/msa_statistics_af3/empirical/profile_lever, whose
    measurements chose the features; the classes come from the pair list alone. Its junction
    case is left out: between the flanks of a maximal unpaired stretch there is no other
    paired position, so the rule that would separate a junction never fires.
    """
    partner = {i: js[-1] for i, js in partners.items() if js}
    classes = np.array(['ext'] * size, dtype=object)
    for i in partner:
        classes[i] = 'stem'
    i = 0
    while i < size:
        if classes[i] != 'ext':
            i += 1
            continue
        j = i
        while j < size and classes[j] == 'ext':
            j += 1
        left, right = i - 1, j
        if left >= 0 and right < size and left in partner and right in partner:
            classes[i:j] = 'hairpin' if partner[left] == right else 'internal'
        i = j
    return classes


def rate_features(sequence: str, pair_map: PairMap) -> Dict[str, np.ndarray]:
    """Per-position structural features for the rate model, each in [0, 1].

    paired    the position has a canonical (Watson-Crick or wobble) partner
    noncan    it pairs, but with none of its partners canonically
    span      the longest canonical pairing distance of the position, over size - 1, so that
              a pair between the two ends reaches exactly 1
    hairpin   it is unpaired in a stretch closed by a single pair
    internal  it is unpaired in a stretch whose two flanks pair, but not with each other:
              a bulge, an internal loop or a junction strand (an unpaired 5' or 3' end
              stays at zero and is the reference level of the model)

    These are the five features that a leave-one-family-out fit picks for the natural
    per-column load (results/ceiling_parametric.md in bachelor_thesis/experiments/profile_hpo,
    while the local GC content and the partner count add nothing). Fitted as weights on these
    five, measured on the same base-identity reading of `canonical` that this function uses,
    they reach Pearson r 0.374; the ridge they replace reached 0.385 with 18 features and with
    DSSR's Leontis-Westhof annotation, which a generator never has. So the predictor is worth
    0.011 here, inside the fold noise of that table.

    That is only how the five were chosen: nothing natural is read here, and the weights are
    searched, not fitted.
    """
    size = pair_map.size
    if len(sequence) != size:
        raise ValueError(f'Sequence of length {len(sequence)} does not match a pair map of size {size}')
    partners = canonical_partners(sequence, pair_map)
    classes = loop_classes(size, partners)
    paired = np.array([bool(partners[i]) for i in range(size)], float)
    noncan = np.array([not partners[i] and bool(pair_map.direct_partners(i)) for i in range(size)], float)
    span = np.array([max((abs(j - i) for j in partners[i]), default=0)
                     for i in range(size)], float) / max(size - 1, 1)
    return {'paired': paired, 'noncan': noncan, 'span': span,
            'hairpin': (classes == 'hairpin').astype(float),
            'internal': (classes == 'internal').astype(float)}


def feature_rates(pair_map: PairMap, sequence: str, weights: Dict[str, float],
                  rate_mean=None) -> PairMap:
    """Per-position rates built from the structure: r_i proportional to exp(sum_k w_k x_ik).

    The result is scaled to mean `rate_mean` (the mean of the map's current rates when that
    is None), so the weights set only the shape of the profile and rate_mean its level.
    All weights zero gives a flat profile. A common factor on every weight is a gamma on
    the profile and the `paired` weight is the log of a paired/unpaired rate ratio, so
    reshape_rates' rate_gamma and rate_paired_scale are not applied on top of this.
    """
    unknown = set(weights) - set(RATE_FEATURES)
    if unknown:
        raise ValueError(f'Unknown rate features: {sorted(unknown)}')
    features = rate_features(sequence, pair_map)
    size = pair_map.size
    exponent = np.zeros(size)
    for name in RATE_FEATURES:
        weight = float(weights.get(name, 0.0))
        if weight:
            exponent += weight * features[name]
    shape = np.exp(exponent - exponent.max())
    rates = np.array([pair_map.mutation_rate(i) for i in range(size)], float)
    target = float(rates.mean()) if rate_mean is None else float(rate_mean)
    return _scaled(pair_map, shape, target)


def validate_sequence(sequence):
    if not isinstance(sequence, str) or not sequence:
        raise ValueError('RNA sequence must be a nonempty string')
    sequence = sequence.upper()
    if set(sequence) - set('ACGU'):
        raise ValueError('RNA sequence must contain only A, C, G and U')
    return sequence


def build_pair_map(sequence, structure, mutation_rate_paired=DEFAULT_MUTATION_RATE_PAIRED,
                   mutation_rate_unpaired=DEFAULT_MUTATION_RATE_UNPAIRED,
                   mutation_rates=None):
    """Validate raw structure and build PairMap without silently dropping bad pairs.

    Accept dot-bracket notation, two-element pairs, or three-element weighted
    interactions. Positions are zero-based. Empty lists mean no interactions.
    A supplied per-position rate list overrides the two scalar rates.
    """
    sequence = validate_sequence(sequence)
    size = len(sequence)
    paired = probability(mutation_rate_paired, 'mutation_rate_paired')
    unpaired = probability(mutation_rate_unpaired, 'mutation_rate_unpaired')
    if isinstance(structure, str):
        if len(structure) != size:
            raise ValueError('Dot-bracket length must equal RNA length')
        stacks = {c: [] for c in '([{<'}
        closing = dict(zip(')]}>', '([{<'))
        raw = []
        for i, char in enumerate(structure):
            if char in stacks:
                stacks[char].append(i)
            elif char in closing:
                stack = stacks[closing[char]]
                if not stack:
                    raise ValueError(f'Unmatched closing bracket at position {i}')
                raw.append((stack.pop(), i))
            elif char != '.':
                raise ValueError(f'Invalid dot-bracket character: {char}')
        if any(stacks.values()):
            raise ValueError('Unmatched opening bracket in structure')
    elif isinstance(structure, dict):
        raw = list(structure.items())
    elif isinstance(structure, (list, tuple, np.ndarray)):
        raw = structure
    else:
        raise ValueError('Structure must be dot-bracket text or a list of pairs')

    interactions = {}
    for pair in raw:
        if not isinstance(pair, (list, tuple, np.ndarray)) or len(pair) not in (2, 3):
            raise ValueError('Each pair must contain two indices and optional strength')
        a, b = pair[:2]
        if any(isinstance(x, bool) or not isinstance(x, Integral) for x in (a, b)):
            raise ValueError('Pair indices must be integers')
        if not (0 <= a < size and 0 <= b < size) or a == b:
            raise ValueError(f'Invalid pair {(a, b)} for sequence length {size}')
        strength = probability(pair[2], 'interaction strength') if len(pair) == 3 else 1.0
        key = tuple(sorted((int(a), int(b))))
        if key in interactions and interactions[key] != strength:
            raise ValueError(f'Conflicting interaction strengths for pair {key}')
        interactions[key] = strength

    # A zero strength explicitly means no interaction; do not let PairMap clamp it.
    triples = [(a, b, strength) for (a, b), strength in interactions.items() if strength > 0]
    if mutation_rates is None:
        paired_positions = {i for a, b, _ in triples for i in (a, b)}
        rates = [paired if i in paired_positions else unpaired for i in range(size)]
    else:
        if not isinstance(mutation_rates, (list, tuple, np.ndarray)) or len(mutation_rates) != size:
            raise ValueError('mutation_rates must have exactly one rate per RNA position')
        rates = [probability(rate, f'mutation_rates[{i}]') for i, rate in enumerate(mutation_rates)]
    return PairMap.from_interactions(size, triples, rates)
