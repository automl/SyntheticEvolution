"""AlphaFold 3 input for one protein chain with a given MSA."""
from __future__ import annotations

from .a3m import Msa


def build(name: str, msa: Msa, seed: int, filler: str = 'a') -> dict:
    """Native AF3 input (chain A) that runs without the data pipeline.

    The paired MSA is empty and there are no templates: for a single chain AF3
    reads the unpaired MSA only (v3.0.1, ``model/features.py``).
    """
    return dict(
        name=name,
        modelSeeds=[int(seed)],
        sequences=[{'protein': dict(
            id='A',
            sequence=msa.query,
            modifications=[],
            unpairedMsa=msa.to_a3m(filler),
            pairedMsa='',
            templates=[],
        )}],
        dialect='alphafold3',
        version=1,
    )
