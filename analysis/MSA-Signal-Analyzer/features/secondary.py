"""Secondary structure (DSSP), backbone angles and structure elements."""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

# Theoretical maximum accessibility per residue (Tien et al. 2013), in A^2.
MAX_ACCESSIBILITY = dict(
    A=129, R=274, N=195, D=193, C=167, E=223, Q=225, G=104, H=224, I=197,
    L=201, K=236, M=224, F=240, P=159, S=155, T=172, W=285, Y=263, V=174,
)
# DSSP's 8 states (and 'P', polyproline, of DSSP 4) reduced to helix, strand, coil.
REDUCED = dict(H='H', G='H', I='H', E='E', B='E')
MIN_LENGTH = dict(H=4, E=2)


def mkdssp() -> str:
    """The mkdssp of this Python environment, else the one on PATH."""
    found = shutil.which('mkdssp', path=str(Path(sys.executable).parent)) or shutil.which('mkdssp')
    if found is None:
        raise RuntimeError('mkdssp not found; install it with: conda install -c conda-forge dssp')
    return found


def run_dssp(model_path, length: int) -> dict:
    """DSSP of a single-chain model whose residues are numbered 1..length.

    Returns per residue: ``state`` (8 states, '-' for none), ``accessibility``
    (A^2), ``partner`` (two zero-based bridge partners, -1 for none) and
    ``parallel`` (whether that bridge is parallel).
    """
    result = subprocess.run(
        [mkdssp(), '--output-format', 'dssp', str(model_path), '/dev/stdout'],
        capture_output=True, text=True, timeout=120,
    )
    if result.returncode != 0:
        raise RuntimeError(f'mkdssp failed on {model_path}: {result.stderr.strip()}')
    lines = result.stdout.splitlines()
    start = next(index for index, line in enumerate(lines) if line.startswith('  #  RESIDUE'))
    records = [line for line in lines[start + 1:] if line[13] != '!']
    if len(records) != length:
        raise ValueError(f'DSSP gives {len(records)} residues for {model_path}, expected {length}')
    # Bridge partners are DSSP's own running numbers; chain breaks take a number too.
    position = {int(line[0:5]): int(line[5:10]) - 1 for line in records}
    state = np.array([line[16] if line[16] != ' ' else '-' for line in records])
    accessibility = np.array([float(line[34:38]) for line in records])
    partner = np.full((length, 2), -1)
    parallel = np.zeros((length, 2), dtype=bool)
    for line in records:
        index = int(line[5:10]) - 1
        for slot, (label, number) in enumerate(((line[23], line[25:29]), (line[24], line[29:33]))):
            if int(number) > 0:
                partner[index, slot] = position[int(number)]
                parallel[index, slot] = label.islower()
    return dict(state=state, accessibility=accessibility, partner=partner, parallel=parallel)


def dihedral(p0, p1, p2, p3):
    """Dihedral angles in degrees for arrays of points (..., 3)."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    x = (v * w).sum(-1)
    y = (np.cross(b1, v) * w).sum(-1)
    return np.degrees(np.arctan2(y, x))


def backbone_angles(model) -> dict:
    """phi, psi, omega, and the C-alpha angle and dihedral, in degrees; NaN where undefined."""
    n, ca, c = model.n, model.ca, model.c
    length = len(ca)
    angles = {name: np.full(length, np.nan) for name in ('phi', 'psi', 'omega', 'ca_angle', 'ca_dihedral')}
    if length < 4:
        return angles
    angles['phi'][1:] = dihedral(c[:-1], n[1:], ca[1:], c[1:])
    angles['psi'][:-1] = dihedral(n[:-1], ca[:-1], c[:-1], n[1:])
    angles['omega'][:-1] = dihedral(ca[:-1], c[:-1], n[1:], ca[1:])
    a, b = ca[:-2] - ca[1:-1], ca[2:] - ca[1:-1]
    cosine = (a * b).sum(-1) / (np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1))
    angles['ca_angle'][1:-1] = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
    angles['ca_dihedral'][1:-2] = dihedral(ca[:-3], ca[1:-2], ca[2:-1], ca[3:])
    return angles


def reduce_states(state) -> np.ndarray:
    """Helix (H, G, I), strand (E, B) or coil (everything else) per residue.

    Helix runs shorter than 4 and strand runs shorter than 2 residues become coil.
    """
    reduced = np.array([REDUCED.get(letter, 'C') for letter in state])
    start = 0
    for index in range(1, len(reduced) + 1):
        if index == len(reduced) or reduced[index] != reduced[start]:
            if index - start < MIN_LENGTH.get(reduced[start], 0):
                reduced[start:index] = 'C'
            start = index
    return reduced


def elements(reduced) -> dict:
    """Runs of one reduced state: ``type`` (H, E, or L for a loop), ``start``, ``end`` (exclusive)."""
    kinds, starts, ends = [], [], []
    start = 0
    for index in range(1, len(reduced) + 1):
        if index == len(reduced) or reduced[index] != reduced[start]:
            kinds.append('L' if reduced[start] == 'C' else reduced[start])
            starts.append(start)
            ends.append(index)
            start = index
    return dict(type=np.array(kinds), start=np.array(starts), end=np.array(ends))
