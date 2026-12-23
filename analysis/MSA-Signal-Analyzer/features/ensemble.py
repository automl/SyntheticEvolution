"""Spread between the diffusion samples of one prediction."""
from __future__ import annotations

import itertools

import numpy as np

from .contacts import contact_map
from .secondary import backbone_angles, reduce_states, run_dssp
from .similarity import lddt, superpose


def circular_spread(degrees) -> np.ndarray:
    """1 - mean resultant length over axis 0: 0 for identical angles, towards 1 for scattered ones."""
    radians = np.radians(degrees)
    return 1 - np.hypot(np.cos(radians).mean(axis=0), np.sin(radians).mean(axis=0))


def sample_spread(top, top_reduced, samples) -> dict:
    """Per-residue and whole-prediction spread of the samples around the top model.

    ``residue``: ``flexibility`` (RMS deviation of the C-alpha position after
    superposition, in A), ``angle_spread`` (mean circular spread of phi and
    psi) and ``state_agreement`` (share of samples with the top model's
    reduced state). ``whole``: mean and lowest lDDT between two samples.
    ``contact_frequency``: share of samples in which a pair is in contact.
    """
    length = len(top.sequence)
    deviations, states, phi, psi, maps = [], [], [], [], []
    for sample in samples:
        rotation, shift = superpose(sample.ca, top.ca)
        deviations.append(((sample.ca @ rotation + shift - top.ca) ** 2).sum(axis=1))
        states.append(reduce_states(run_dssp(sample.path, length)['state']))
        angles = backbone_angles(sample)
        phi.append(angles['phi'])
        psi.append(angles['psi'])
        maps.append(contact_map(sample.ca))
    between = [lddt(a.ca, b.ca) for a, b in itertools.combinations(samples, 2)]
    return dict(
        residue=dict(
            flexibility=np.sqrt(np.mean(deviations, axis=0)),
            angle_spread=(circular_spread(np.array(phi)) + circular_spread(np.array(psi))) / 2,
            state_agreement=(np.array(states) == top_reduced).mean(axis=0),
        ),
        whole=dict(
            sample_lddt_mean=float(np.mean(between)) if between else float('nan'),
            sample_lddt_min=float(np.min(between)) if between else float('nan'),
        ),
        contact_frequency=np.mean(maps, axis=0),
    )
