"""Read AlphaFold 3 output: models, their samples and the confidence files."""
from __future__ import annotations

import csv
import json
import tarfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

from hpo.pipeline.extraction import THREE_TO_ONE

MODEL_SUFFIX = '_model.cif'


@dataclass
class Model:
    """Backbone of one single-chain model; rows are the residues of the sequence."""
    path: Path              # the mmCIF on disk (DSSP reads it)
    sequence: str
    n: np.ndarray           # (L, 3)
    ca: np.ndarray
    c: np.ndarray
    cb: np.ndarray          # virtual C-beta for glycine
    plddt: np.ndarray       # (L,), the C-alpha value


@dataclass
class Prediction:
    """One AF3 prediction: the top-ranked model and all diffusion samples."""
    top: Model
    samples: list = field(default_factory=list)
    pae: Optional[np.ndarray] = None            # (L, L)
    summary: dict = field(default_factory=dict)  # ptm, ranking_score, ...


def virtual_cb(n, ca, c):
    """Ideal C-beta position from the backbone (as in trRosetta)."""
    b, c_ = ca - n, c - ca
    return -0.58273431 * np.cross(b, c_) + 0.56802827 * b - 0.54067466 * c_ + ca


def load_model(path) -> Model:
    from Bio.PDB.MMCIFParser import MMCIFParser

    chain = next(iter(MMCIFParser(QUIET=True).get_structure('model', str(path))[0]))
    residues = [residue for residue in chain if residue.id[0] == ' ']
    try:
        sequence = ''.join(THREE_TO_ONE[residue.get_resname().upper()] for residue in residues)
        n, ca, c = (np.array([residue[atom].coord for residue in residues], dtype=float)
                    for atom in ('N', 'CA', 'C'))
    except KeyError as missing:
        raise ValueError(f'{path}: non-standard residue or missing backbone atom {missing}') from None
    cb = virtual_cb(n, ca, c)
    for index, residue in enumerate(residues):
        if 'CB' in residue:
            cb[index] = residue['CB'].coord
    plddt = np.array([residue['CA'].get_bfactor() for residue in residues], dtype=float)
    return Model(Path(path), sequence, n, ca, c, cb, plddt)


def _unpack(archive: Path, scratch: Path) -> Path:
    """Extract the models and confidence files of an archive; other members are left out."""
    target = scratch / archive.name.split('.')[0]
    target.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive, 'r:gz') as tar:
        for member in tar.getmembers():
            name = member.name[2:] if member.name.startswith('./') else member.name
            wanted = name.endswith(('model.cif', 'confidences.json')) or name == 'ranking_scores.csv'
            if not member.isfile() or not wanted or name.startswith('/') or '..' in Path(name).parts:
                continue
            destination = target / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            with tar.extractfile(member) as stream:
                destination.write_bytes(stream.read())
    return target


def load_prediction(source, scratch=None) -> Prediction:
    """Load a prediction from a single mmCIF, an AF3 output directory or its archive.

    An archive is unpacked into ``scratch`` (models and confidence files only).
    A single mmCIF gives a prediction without samples and confidences.
    """
    source = Path(source)
    if source.is_file() and source.suffix == '.cif':
        return Prediction(load_model(source))
    if source.is_file():
        if scratch is None:
            raise ValueError('An archive needs a scratch directory to unpack into')
        source = _unpack(source, Path(scratch))
    tops = sorted(source.glob(f'*{MODEL_SUFFIX}'))
    if len(tops) != 1:
        raise ValueError(f'{source} holds {len(tops)} top-level models, expected one')
    name = tops[0].name[:-len(MODEL_SUFFIX)]
    with open(source / 'ranking_scores.csv') as stream:
        ranking = list(csv.DictReader(stream))
    samples = [load_model(source / f"seed-{row['seed']}_sample-{row['sample']}" / 'model.cif')
               for row in ranking]
    confidences = json.loads((source / f'{name}_confidences.json').read_text())
    summary = json.loads((source / f'{name}_summary_confidences.json').read_text())
    return Prediction(
        top=load_model(tops[0]),
        samples=samples,
        pae=np.array(confidences['pae'], dtype=float),
        summary={key: summary[key] for key in ('ptm', 'ranking_score', 'fraction_disordered', 'has_clash')},
    )
