"""Signal 9: conserved motifs and the order of their columns."""
import numpy as np
import pytest

from conftest import load

a3m = load('a3m')
motifs = load('signals.s09_motifs')

REAL = {name: spec['real'] for name, spec in motifs.PARAMETERS.items()}
SCRAMBLED = dict(order_fidelity=0.0, displacement=1.0)
# Four motifs with different letters each; the second has a free position (x).
PLANTED = {5: 'GKTSLV', 20: 'CPHxDWY', 34: 'NERA', 44: 'FDGQTIMK'}


def rng(seed=0):
    return np.random.default_rng(seed)


@pytest.fixture(scope='module')
def planted():
    """Half of the cells substituted at random, 5 percent of them in the motif columns."""
    draw = rng(3)
    letters = np.frombuffer(a3m.AMINO_ACIDS.encode(), dtype=np.uint8)
    query = draw.choice(letters, size=60)
    rate = np.full(60, 0.5)
    for start, motif in PLANTED.items():
        for offset, letter in enumerate(motif):
            if letter != 'x':
                query[start + offset] = ord(letter)
                rate[start + offset] = 0.05
    residues = np.tile(query, (300, 1))
    changed = draw.random(residues.shape) < rate
    changed[0] = False
    residues[changed] = draw.choice(np.append(letters, a3m.GAP), size=changed.sum())
    deletions = (draw.random(residues.shape) < 0.02) * draw.integers(1, 6, residues.shape)
    deletions[0] = 0
    return a3m.Msa(residues, deletions.astype(np.uint16))


def conserved_columns():
    return np.array([start + offset for start, motif in PLANTED.items()
                     for offset, letter in enumerate(motif) if letter != 'x'])


def inject(msa, seed=1, **changed):
    baseline, state = motifs.remove(msa, None, rng())
    return motifs.inject(baseline, state, {**REAL, **changed}, None, rng(seed))


def mean_recovered(msa, seeds=20, **changed):
    results = [motifs.recover(inject(msa, seed=seed, **changed)) for seed in range(seeds)]
    return {key: np.mean([result[key] for result in results]) for key in results[0]}


def test_recover_finds_the_planted_motifs(planted):
    _, state = motifs.remove(planted, None, rng())
    assert np.array_equal(np.flatnonzero(state['motif'] >= 0), conserved_columns())
    assert state['motif'].max() + 1 == len(PLANTED)
    assert motifs.recover(planted) == pytest.approx(dict(
        motif_columns=len(conserved_columns()) / 60, order=1.0, displacement=0.0))


def test_a_column_of_mostly_gaps_is_not_conserved(planted):
    gappy = planted.copy()
    gappy.residues[1:200, 6] = a3m.GAP      # the second column of the first motif: now a free position
    assert motifs.recover(gappy)['motif_columns'] == pytest.approx((len(conserved_columns()) - 1) / 60)
    gappy.residues[1:200, 7] = a3m.GAP      # two in a row end the motif: G is left alone, S-L-V is too short
    assert motifs.recover(gappy)['motif_columns'] == pytest.approx((len(conserved_columns()) - 6) / 60)


def test_real_parameters_give_the_real_msa_back(planted, small_msa):
    for msa in (planted, small_msa):
        again = inject(msa)
        assert np.array_equal(again.residues, msa.residues)
        assert np.array_equal(again.deletions, msa.deletions)
    # Each parameter at its real value is enough.
    for name, value in REAL.items():
        assert np.array_equal(inject(planted, **{**SCRAMBLED, name: value}).residues, planted.residues)


def test_query_row_and_shape_never_change(planted):
    baseline, _ = motifs.remove(planted, None, rng())
    lowest = {name: spec['lower'] for name, spec in motifs.PARAMETERS.items()}
    highest = {name: spec['upper'] for name, spec in motifs.PARAMETERS.items()}
    for msa in (baseline, inject(planted, **lowest), inject(planted, **highest), inject(planted, **SCRAMBLED)):
        assert msa.residues.shape == planted.residues.shape
        assert np.array_equal(msa.residues[0], planted.residues[0])
        assert np.array_equal(msa.deletions, planted.deletions)


def test_removal_moves_whole_columns_inside_their_motif(planted):
    baseline, state = motifs.remove(planted, None, rng())
    assert not np.array_equal(baseline.residues, planted.residues)
    assert np.array_equal(baseline.deletions, planted.deletions)
    outside = state['motif'] < 0
    assert np.array_equal(baseline.residues[:, outside], planted.residues[:, outside])
    # Inside a motif the conserved columns are the real ones in another order.
    assert np.array_equal(baseline.residues[1:], planted.residues[1:, state['order']])
    for index in range(len(PLANTED)):
        members = np.flatnonzero(state['motif'] == index)
        assert sorted(state['order'][members]) == list(members)
    # So every row keeps its letters and gaps, and two non-query rows stay as far apart as they were.
    assert np.array_equal(np.sort(baseline.residues, axis=1), np.sort(planted.residues, axis=1))
    distance = lambda msa: (msa.residues[1:40, None] != msa.residues[None, 1:40]).sum(axis=2)
    assert np.array_equal(distance(baseline), distance(planted))
    # The same columns are conserved, so the motifs are found again.
    assert motifs.recover(baseline)['motif_columns'] == motifs.recover(planted)['motif_columns']
    assert np.array_equal(motifs.remove(baseline, None, rng())[1]['motif'], state['motif'])


def test_removal_takes_the_order_away(planted, small_msa):
    for msa in (planted, small_msa):
        real = motifs.recover(msa)
        removed = motifs.recover(motifs.remove(msa, None, rng())[0])
        assert real['order'] > 0.95 and removed['order'] < 0.4
        assert real['displacement'] <= 1 < removed['displacement']


def test_order_fidelity_is_the_share_of_columns_that_stay(planted):
    order = {share: mean_recovered(planted, **{**SCRAMBLED, 'order_fidelity': share})['order']
             for share in (0.0, 0.5, 0.9)}
    assert order[0.0] < order[0.5] - 0.2 < order[0.9] - 0.4
    assert order[0.5] == pytest.approx(0.6, abs=0.1)    # half stay, and some of the others by chance


def test_displacement_is_how_far_columns_move(planted):
    recovered = {far: mean_recovered(planted, **{**SCRAMBLED, 'displacement': far}) for far in (0.1, 0.3, 0.6, 1.0)}
    for near, far in ((0.1, 0.3), (0.3, 0.6), (0.6, 1.0)):
        assert recovered[near]['displacement'] < recovered[far]['displacement']
        assert recovered[near]['order'] > recovered[far]['order']
    # Scrambled motifs are what the removal leaves.
    removed = motifs.recover(motifs.remove(planted, None, rng())[0])
    assert recovered[1.0]['order'] == pytest.approx(removed['order'], abs=0.15)


def test_the_same_seed_gives_the_same_msa(planted):
    half = dict(order_fidelity=0.5, displacement=0.5)
    first, second = inject(planted, seed=5, **half), inject(planted, seed=5, **half)
    assert np.array_equal(first.residues, second.residues)
    assert any(not np.array_equal(first.residues, inject(planted, seed=seed, **half).residues) for seed in (6, 7, 8))


def test_recover_works_on_a_few_rows_and_on_the_query_alone(planted, small_msa):
    for msa in (planted, small_msa):
        few = motifs.recover(msa.subsample(8, rng()))
        assert all(np.isfinite(value) for value in few.values())
        alone = motifs.recover(a3m.Msa(msa.residues[:1], msa.deletions[:1]))
        assert set(alone.values()) == {0.0}
