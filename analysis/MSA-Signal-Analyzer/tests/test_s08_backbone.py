"""Signal 8: Gly columns, Pro columns and stretches free of Pro."""
import numpy as np
import pytest

from conftest import load

a3m = load('a3m')
backbone = load('signals.s08_backbone')

REAL = {name: spec['real'] for name, spec in backbone.PARAMETERS.items()}
GLYCINE, PROLINE = [4, 12, 30, 44], [8, 25, 38, 52]
STRETCHES = [(10, 17), (46, 51)]    # column 12 is a Gly column inside a stretch


def rng(seed=0):
    return np.random.default_rng(seed)


@pytest.fixture(scope='module')
def planted():
    """Random substitutions (2 percent Pro), four Gly columns, four Pro columns and two Pro-free stretches."""
    draw = rng(7)
    letters = np.frombuffer(a3m.AMINO_ACIDS.encode(), dtype=np.uint8)
    residues = np.tile(draw.choice(letters, size=60), (300, 1))
    changed = draw.random(residues.shape) < 0.4
    residues[changed] = draw.choice(letters, size=changed.sum())
    for start, end in STRETCHES:
        block = residues[:, start:end]
        block[block == ord('P')] = ord('S')
    for columns, letter in ((GLYCINE, 'G'), (PROLINE, 'P')):
        for column in columns:
            residues[draw.random(300) < 0.96, column] = ord(letter)
    residues[draw.random(residues.shape) < 0.05] = a3m.GAP
    residues[0] = np.where(residues[0] == a3m.GAP, ord('A'), residues[0])
    deletions = (draw.random(residues.shape) < 0.02) * draw.integers(1, 6, residues.shape)
    deletions[0] = 0
    return a3m.Msa(residues, deletions.astype(np.uint16))


def inject(msa, seed=1, **changed):
    baseline, state = backbone.remove(msa, None, rng())
    return backbone.inject(baseline, state, {**REAL, **changed}, None, rng(seed))


def test_recover_finds_what_was_planted(planted):
    assert backbone.recover(planted) == pytest.approx(dict(
        glycine_columns=4 / 60, proline_columns=4 / 60, proline_free=(7 + 5) / 60))


def test_real_parameters_give_the_real_msa_back(planted, small_msa):
    for msa in (planted, small_msa):
        again = inject(msa)
        assert np.array_equal(again.residues, msa.residues)
        assert np.array_equal(again.deletions, msa.deletions)


def test_query_row_and_shape_never_change(planted):
    baseline, _ = backbone.remove(planted, None, rng())
    lowest = {name: spec['lower'] for name, spec in backbone.PARAMETERS.items()}
    highest = {name: spec['upper'] for name, spec in backbone.PARAMETERS.items()}
    for msa in (baseline, inject(planted, **lowest), inject(planted, **highest)):
        assert msa.residues.shape == planted.residues.shape
        assert np.array_equal(msa.residues[0], planted.residues[0])
        assert np.array_equal(msa.deletions, planted.deletions)


def test_removal_is_a_relabeling(planted):
    baseline, state = backbone.remove(planted, None, rng())
    assert np.array_equal(baseline.deletions, planted.deletions)
    assert np.array_equal(baseline.residues == a3m.GAP, planted.residues == a3m.GAP)
    counts = lambda msa: [sorted(np.unique(column, return_counts=True)[1]) for column in msa.residues[1:].T]
    assert counts(baseline) == counts(planted)
    # The joint table of two columns keeps its counts: mutual information is unchanged.
    for pair in ([4, 8], [12, 13], [30, 47]):
        joint = lambda msa: sorted(np.unique(msa.residues[1:, pair], axis=0, return_counts=True)[1])
        assert joint(baseline) == joint(planted)
    # Two non-query rows differ in the same columns as before.
    differ = lambda msa: msa.residues[1:40, None] != msa.residues[None, 1:40]
    assert np.array_equal(differ(baseline), differ(planted))
    # Only the planted columns and stretches changed, and one pair of letters in each.
    changed = np.flatnonzero((baseline.residues != planted.residues).any(axis=0))
    assert set(changed) == set(GLYCINE + PROLINE + [c for start, end in STRETCHES for c in range(start, end)])
    for column in changed:
        cells = baseline.residues[:, column] != planted.residues[:, column]
        assert len(np.unique(planted.residues[cells, column])) <= 2
    assert not np.isin(state['partner'], [backbone.GLY, backbone.PRO]).any()
    assert (state['partner'][state['stretch'] >= 0] != backbone.INDEX[planted.residues[0]][state['stretch'] >= 0]).all()


def test_removal_leaves_no_signal(planted, small_msa):
    baseline, state = backbone.remove(planted, None, rng())
    assert set(backbone.recover(baseline).values()) == {0.0}
    assert (baseline.residues[1:, GLYCINE] == ord('G')).mean() < 0.05
    assert (baseline.residues[1:, GLYCINE] == ord('A')).mean() > 0.85
    # Pro is written into the stretches at the share of the letter it changes places with.
    written = (baseline.residues[1:, 46:51] == ord('P')).mean(axis=0)
    partner = backbone.LETTERS[state['partner'][46:51]]
    assert np.array_equal(written, (planted.residues[1:, 46:51] == partner).mean(axis=0))
    assert (written >= backbone.PRO_FREE).all()
    real = backbone.recover(small_msa)
    removed = backbone.recover(backbone.remove(small_msa, None, rng())[0])
    assert real['glycine_columns'] > 0 and removed['glycine_columns'] == 0
    assert removed['proline_free'] < 0.2 * real['proline_free']


def test_each_parameter_restores_its_own_columns(planted):
    real = backbone.recover(planted)
    for share in (0.0, 0.25, 0.5, 0.75):
        assert backbone.recover(inject(planted, glycine_retention=share)) == pytest.approx(
            {**real, 'glycine_columns': share * real['glycine_columns']})
        assert backbone.recover(inject(planted, proline_retention=share)) == pytest.approx(
            {**real, 'proline_columns': share * real['proline_columns']})
    assert backbone.recover(inject(planted, proline_exclusion=0.0)) == pytest.approx({**real, 'proline_free': 0.0})
    half = backbone.recover(inject(planted, proline_exclusion=0.5))
    assert half['proline_free'] in (pytest.approx(7 / 60), pytest.approx(5 / 60))
    assert (half['glycine_columns'], half['proline_columns']) == (real['glycine_columns'], real['proline_columns'])


def test_the_same_seed_gives_the_same_msa(planted):
    half = {name: 0.5 for name in REAL}
    first, second = inject(planted, seed=5, **half), inject(planted, seed=5, **half)
    assert np.array_equal(first.residues, second.residues)
    assert any(not np.array_equal(first.residues, inject(planted, seed=seed, **half).residues) for seed in (6, 7, 8))


def test_recover_works_on_a_few_rows_and_on_the_query_alone(planted, small_msa):
    for msa in (planted, small_msa):
        few = backbone.recover(msa.subsample(8, rng()))
        assert all(np.isfinite(value) for value in few.values())
        alone = backbone.recover(a3m.Msa(msa.residues[:1], msa.deletions[:1]))
        assert set(alone.values()) == {0.0}
