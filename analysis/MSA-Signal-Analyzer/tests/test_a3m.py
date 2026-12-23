"""MSA parsing as AF3 does it, writing, subsampling, Neff, and the AF3 input."""
import gzip
import json

import numpy as np
import pytest

from conftest import REAL_MSA, load, need

a3m = load('a3m')
af3_input = load('af3_input')

TEXT = '>query\nACDE\n>one\nAc-DE\n>two\nggACDEtt\n>three\nA-DEk\n>four\nA-DE\n'


def test_rows_are_split_into_residues_and_deletion_counts():
    msa = a3m.Msa.from_a3m(TEXT)
    # 'ggACDEtt' repeats the query and 'A-DE' repeats 'A-DEk' once lowercase is removed.
    assert [row.tobytes().decode() for row in msa.residues] == ['ACDE', 'A-DE']
    assert msa.query == 'ACDE'
    # 'Ac-DE': one lowercase letter before the gap column.
    assert msa.deletions.tolist() == [[0, 0, 0, 0], [0, 1, 0, 0]]


def test_af3_docstring_example():
    # msa_features.extract_msa_features: "Ai-CiDiiiEFa" -> "A-CDEF", [0, 1, 0, 1, 3, 0].
    msa = a3m.Msa.from_a3m('>query\nA-CDEF\n>x\nAi-CiDiiiEFa\n')
    assert msa.deletions[0].tolist() == [0, 0, 0, 0, 0, 0]
    assert a3m.Msa.from_a3m('>q\nAi-CiDiiiEFa\n').deletions[0].tolist() == [0, 1, 0, 1, 3, 0]
    assert msa.rows == 1    # the second row has the query's aligned part


def test_max_rows_keeps_the_first_rows():
    assert a3m.Msa.from_a3m(TEXT, max_rows=1).rows == 1


def test_rows_of_different_width_are_rejected():
    with pytest.raises(ValueError, match='aligned columns'):
        a3m.Msa.from_a3m('>q\nACDE\n>x\nACD\n')


def test_write_and_read_back(real_msa):
    again = a3m.Msa.from_a3m(real_msa.to_a3m())
    assert np.array_equal(again.residues, real_msa.residues)
    assert np.array_equal(again.deletions, real_msa.deletions)
    # Another filler letter is the same MSA for AF3.
    other = a3m.Msa.from_a3m(real_msa.to_a3m(filler='w'))
    assert np.array_equal(other.deletions, real_msa.deletions)


def test_real_msa_matches_the_af3_file(real_msa):
    with gzip.open(need(REAL_MSA), 'rt') as stream:
        chain = json.load(stream)['sequences'][0]['protein']
    assert real_msa.query == chain['sequence']
    assert real_msa.columns == len(chain['sequence'])
    assert 1 < real_msa.rows <= chain['unpairedMsa'].count('>')
    # Every kept row is unique in its aligned part.
    assert len({row.tobytes() for row in real_msa.residues}) == real_msa.rows
    assert real_msa.deletions.any()


def test_subsample_keeps_the_query_and_the_order(small_msa):
    sub = small_msa.subsample(50, np.random.default_rng(0))
    assert sub.rows == 50 and sub.query == small_msa.query
    positions = [int(np.flatnonzero((small_msa.residues == row).all(axis=1))[0]) for row in sub.residues]
    assert positions == sorted(positions)
    assert small_msa.subsample(10 ** 6, np.random.default_rng(0)).rows == small_msa.rows


def test_neff_counts_similar_rows_once():
    rows = ['ACDEFGHIKL', 'ACDEFGHIKV', 'WWWWWWWWWW']   # the first two are 90% identical
    msa = a3m.Msa.from_a3m(''.join(f'>r{i}\n{row}\n' for i, row in enumerate(rows)))
    assert msa.neff(identity=0.8) == pytest.approx(2.0)
    assert msa.neff(identity=0.95) == pytest.approx(3.0)


def test_frequencies_leave_out_gaps_and_the_query():
    msa = a3m.Msa.from_a3m('>q\nAC\n>a\nD-\n>b\nDE\n>c\nEE\n')
    table = a3m.frequencies(msa)
    assert table[0, a3m.AMINO_ACIDS.index('D')] == pytest.approx(2 / 3)
    assert table[1, a3m.AMINO_ACIDS.index('E')] == pytest.approx(1.0)
    assert table.sum(axis=1).tolist() == pytest.approx([1.0, 1.0])


def test_every_amino_acid_has_one_class():
    assert sorted(a3m.CLASS_OF) == sorted(a3m.AMINO_ACIDS)


def test_af3_input_holds_the_msa_and_the_seed(small_msa):
    data = af3_input.build('point_0', small_msa, seed=7)
    chain = data['sequences'][0]['protein']
    assert data['modelSeeds'] == [7] and data['name'] == 'point_0'
    assert chain['sequence'] == small_msa.query
    assert chain['pairedMsa'] == '' and chain['templates'] == []
    assert a3m.Msa.from_a3m(chain['unpairedMsa']).rows == small_msa.rows
