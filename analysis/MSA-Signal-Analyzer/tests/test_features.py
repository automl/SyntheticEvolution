"""The analyzer: feature cloud of a prediction (layer 1) and differences between two (layer 2)."""
import itertools

import numpy as np
import pytest

from conftest import ARCHIVES, CASP, load, need
from hpo.pipeline.extraction import contact_pairs
from hpo.pipeline.scoring import USALIGN, score_lddt, score_tm

structure = load('features.structure')
secondary = load('features.secondary')
similarity = load('features.similarity')
contacts = load('features.contacts')
geometry = load('features.geometry')
analyzer = load('features.analyzer')
categories = load('features.categories')

MODELS = CASP / 'real_msa/models'


@pytest.fixture(scope='module')
def mixed():
    """T1132-D1: three helices and a four-stranded antiparallel sheet."""
    prediction = structure.load_prediction(need(MODELS / 'T1132-D1.cif'))
    return prediction, analyzer.analyze(prediction)


@pytest.fixture(scope='module')
def sampled(tmp_path_factory):
    """Two predictions of one protein, each with its five diffusion samples."""
    scratch = tmp_path_factory.mktemp('archives')
    other = ARCHIVES.parents[1] / 'nomsa/archives'
    predictions = [structure.load_prediction(need(folder / 'rna_00002.tar.gz'), scratch / name)
                   for name, folder in (('default', ARCHIVES), ('nomsa', other))]
    return predictions, [analyzer.analyze(prediction) for prediction in predictions]


# ---- structure and similarity -------------------------------------------------

def test_prediction_from_an_archive_has_samples_and_confidences(sampled):
    prediction = sampled[0][0]
    length = len(prediction.top.sequence)
    assert len(prediction.samples) == 5
    assert prediction.pae.shape == (length, length)
    assert set(prediction.summary) == {'ptm', 'ranking_score', 'fraction_disordered', 'has_clash'}
    assert prediction.top.ca.shape == (length, 3) and (prediction.top.plddt > 0).all()


def test_similarity_agrees_with_the_hpo_scoring(sampled):
    models = [model for prediction in sampled[0] for model in prediction.samples]
    for a, b in list(itertools.combinations(models, 2))[::3]:
        assert similarity.lddt(a.ca, b.ca) == pytest.approx(score_lddt(a.path, b.path, a.sequence)['lddt'])
        if USALIGN.is_file():
            assert similarity.tm_score(a.ca, b.ca) == pytest.approx(score_tm(a.path, b.path)['tm'], abs=0.02)


def test_contact_map_is_the_hpo_contact_list(mixed):
    model = mixed[0].top
    pairs = np.argwhere(np.triu(contacts.contact_map(model.ca)))
    assert [tuple(pair) for pair in pairs] == contact_pairs(model.path, model.sequence)


# ---- secondary structure ------------------------------------------------------

def test_short_runs_become_coil_and_elements_cover_the_chain():
    reduced = secondary.reduce_states(np.array(list('-HHH-HHHHH-E-EE-GGGG')))
    assert ''.join(reduced) == 'CCCCCHHHHHCCCEECHHHH'
    element = secondary.elements(reduced)
    assert ''.join(element['type']) == 'LHLELH'
    assert element['start'].tolist() == [0, 5, 10, 13, 15, 16]
    assert element['end'].tolist() == [5, 10, 13, 15, 16, 20]


def test_known_secondary_structure_is_found(mixed):
    _, cloud = mixed
    assert cloud['whole']['helices'] == 3 and cloud['whole']['strands'] == 4
    helix = cloud['residue']['reduced'] == 'H'
    assert -75 < np.nanmean(cloud['residue']['phi'][helix]) < -50
    assert 85 < np.nanmean(cloud['residue']['ca_angle'][helix]) < 97
    strand = cloud['residue']['reduced'] == 'E'
    assert np.nanmean(cloud['residue']['psi'][strand]) > 90


def test_strand_partners_and_element_pairs(mixed):
    _, cloud = mixed
    element, pair = cloud['element'], cloud['pair']
    strands = np.flatnonzero(element['type'] == 'E')
    assert (element['partner'][strands, 0] >= 0).all()          # every strand is in the sheet
    assert not element['parallel'][strands, 0].any()            # and it is antiparallel
    assert set(element['partner'][strands, 0]) <= set(strands)
    assert len(pair['a']) > 0 and ((pair['angle'] >= 0) & (pair['angle'] <= 180)).all()
    # Paired antiparallel strands point in opposite directions.
    first = strands[0]
    row = np.flatnonzero((pair['a'] == min(first, element['partner'][first, 0]))
                         & (pair['b'] == max(first, element['partner'][first, 0])))
    assert pair['angle'][row[0]] > 120


def test_geometry_of_ideal_shapes():
    line = np.arange(10)[:, None] * np.array([[0.0, 0.0, 3.3]])
    assert geometry.axis(line, 'E') == pytest.approx([0, 0, 1])
    assert geometry.bend(line, 'E') == pytest.approx(0, abs=1e-4)
    assert np.isnan(geometry.axis(line[:4], 'H')).all()         # a helix of 4 has no axis
    # A perfectly amphipathic strand: hydrophobic at every second position.
    assert geometry.hydrophobic_moment('IKIKIKIK', 'E') > geometry.hydrophobic_moment('IIIIKKKK', 'E')


# ---- the cloud ----------------------------------------------------------------

def test_tables_have_one_row_per_residue_element_and_pair(mixed):
    prediction, cloud = mixed
    length = len(prediction.top.sequence)
    assert all(len(values) == length for values in cloud['residue'].values())
    count = len(cloud['element']['type'])
    assert all(len(values) == count for values in cloud['element'].values())
    assert cloud['element']['length'].sum() == length
    assert len({len(values) for values in cloud['pair'].values()}) == 1
    # Each residue class is somewhere, and core plus surface contacts are all contacts.
    whole = cloud['whole']
    assert (whole['contacts_core_core'] + whole['contacts_core_surface'] + whole['contacts_surface_surface']
            == whole['contacts_short'] + whole['contacts_medium'] + whole['contacts_long'])


def test_samples_give_the_stochastic_features(sampled):
    cloud = sampled[1][0]
    residue = cloud['residue']
    assert (residue['flexibility'] >= 0).all()
    assert ((residue['state_agreement'] >= 0) & (residue['state_agreement'] <= 1)).all()
    assert ((residue['angle_spread'][1:-1] >= 0) & (residue['angle_spread'][1:-1] <= 1)).all()
    frequency = cloud['matrix']['contact_frequency']
    assert frequency.min() >= 0 and frequency.max() <= 1
    assert 0 < cloud['whole']['sample_lddt_min'] <= cloud['whole']['sample_lddt_mean'] <= 1


def test_cloud_survives_saving(mixed, tmp_path):
    _, cloud = mixed
    analyzer.save(cloud, tmp_path / 'cloud.npz')
    loaded = analyzer.load(tmp_path / 'cloud.npz')
    assert loaded['sequence'] == cloud['sequence']
    np.testing.assert_equal(loaded['whole'], cloud['whole'])
    for table in analyzer.TABLES:
        assert set(loaded[table]) == set(cloud[table])
        for name, values in cloud[table].items():
            np.testing.assert_array_equal(loaded[table][name], values.astype(loaded[table][name].dtype))


# ---- differences --------------------------------------------------------------

def test_a_prediction_against_itself_is_zero_everywhere(sampled):
    cloud = sampled[1][0]
    result = categories.compare(cloud, cloud)
    assert result['tm'] == pytest.approx(1.0)
    assert [result[name] for name in categories.NAMES] == pytest.approx([0.0] * 11, abs=1e-9)


def test_two_different_predictions_differ(sampled):
    with_msa, without = sampled[1]
    result = categories.categories(without, [with_msa])
    assert set(result) == {'tm', *categories.NAMES}
    assert result['tm'] < 0.9 and result['global'] > 0.1
    assert all(np.isfinite(value) for value in result.values())


def test_elements_are_matched_by_type_and_overlap():
    def table(rows):
        kinds, starts, ends = zip(*rows)
        return dict(type=np.array(kinds), start=np.array(starts), end=np.array(ends))

    reference = table([('L', 0, 2), ('H', 2, 12), ('L', 12, 15), ('E', 15, 20)])
    shifted = table([('L', 0, 4), ('H', 4, 13), ('L', 13, 16), ('H', 16, 20)])
    # The helix moved by two and one residues; the strand became a helix and has no match.
    assert categories.match_elements(shifted, reference) == [(1, 1)]
