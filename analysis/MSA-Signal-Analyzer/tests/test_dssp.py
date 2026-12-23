"""DSSP on AlphaFold 3 models: the two things that could break the analyzer.

1. mkdssp (4.4 and later) is strict about its mmCIF input and may reject a
   predicted model.
2. Biopython's ``Bio.PDB.DSSP`` wrapper expects the classic DSSP output, and
   newer mkdssp versions write mmCIF by default.

The model is an AF3 prediction from the thesis repo next to this one.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from Bio.PDB import MMCIFParser
from Bio.PDB.DSSP import DSSP

ROOT = Path(__file__).resolve().parents[3]
MODEL = (ROOT.parent / 'bachelorthesis-docs/experiments/datasets/casp_20'
         / 'real_msa/models/T1104-D1.cif')
# The environment's own mkdssp, also when the environment is not activated.
MKDSSP = shutil.which('mkdssp', path=str(Path(sys.executable).parent)) or shutil.which('mkdssp')
STATES = set('HBEGITSP-')

pytestmark = [
    pytest.mark.skipif(MKDSSP is None, reason='mkdssp is not installed'),
    pytest.mark.skipif(not MODEL.is_file(), reason=f'no AF3 model at {MODEL}'),
]


@pytest.fixture(scope='module')
def structure():
    return MMCIFParser(QUIET=True).get_structure('model', str(MODEL))


def residue_count(structure):
    return sum(1 for _ in structure[0].get_residues())


def classic_records(text):
    """The per-residue lines of a classic DSSP file (chain breaks left out)."""
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith('  #  RESIDUE'))
    return [line for line in lines[start + 1:] if line[13] != '!']


def test_mkdssp_accepts_an_af3_model(structure, tmp_path):
    output = tmp_path / 'model.dssp'
    result = subprocess.run(
        [MKDSSP, '--output-format', 'dssp', str(MODEL), str(output)],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    records = classic_records(output.read_text())
    assert len(records) == residue_count(structure)
    states = {line[16] if line[16] != ' ' else '-' for line in records}
    assert states <= STATES
    # A folded domain has helix or strand; all coil would mean DSSP found no H-bonds.
    assert states & set('HE')


def test_biopython_wrapper_reads_an_af3_model(structure):
    dssp = DSSP(structure[0], str(MODEL), dssp=MKDSSP)
    assert len(dssp) == residue_count(structure)
    sequence = ''.join(dssp[key][1] for key in dssp.keys())
    states = {dssp[key][2] for key in dssp.keys()}
    assert len(sequence) == residue_count(structure)
    assert states <= STATES
    assert states & set('HE')
    # Relative accessibility is a number for every residue, not 'NA'.
    assert all(isinstance(dssp[key][3], float) for key in dssp.keys())
