"""Shape of the elements and of the whole model."""
from __future__ import annotations

import numpy as np

from .contacts import CUTOFF, contact_map
from .similarity import distances

# Eisenberg consensus hydrophobicity.
HYDROPHOBICITY = dict(
    A=0.62, R=-2.53, N=-0.78, D=-0.90, C=0.29, Q=-0.85, E=-0.74, G=0.48, H=-0.40, I=1.38,
    L=1.06, K=-1.50, M=0.64, F=1.19, P=0.12, S=-0.18, T=-0.05, W=0.81, Y=0.26, V=1.08,
)
PERIOD = dict(H=3.6, E=2.0)
MIN_BEND_LENGTH = 8


def axis(ca, kind):
    """Unit direction of an element from its N to its C end; NaN if too short.

    A helix axis runs through the centers of four consecutive C-alpha atoms,
    a strand or loop axis through the C-alpha atoms themselves.
    """
    points = (ca[:-3] + ca[1:-2] + ca[2:-1] + ca[3:]) / 4 if kind == 'H' and len(ca) >= 5 else ca
    if kind == 'H' and len(ca) < 5 or len(points) < 2:
        return np.full(3, np.nan)
    direction = np.linalg.svd(points - points.mean(axis=0))[2][0]
    return direction if direction @ (points[-1] - points[0]) >= 0 else -direction


def angle(a, b) -> float:
    """Angle in degrees between two directions; NaN if one is undefined."""
    if np.isnan(a).any() or np.isnan(b).any():
        return float('nan')
    return float(np.degrees(np.arccos(np.clip(a @ b, -1, 1))))


def bend(ca, kind) -> float:
    """Angle between the axes of the two halves of an element of at least 8 residues."""
    if len(ca) < MIN_BEND_LENGTH:
        return float('nan')
    half = len(ca) // 2
    return angle(axis(ca[:half], kind), axis(ca[half:], kind))


def hydrophobic_moment(sequence, kind) -> float:
    """Mean hydrophobic moment at the period of the element type (3.6 or 2); NaN for loops."""
    if kind not in PERIOD or not sequence:
        return float('nan')
    values = np.array([HYDROPHOBICITY[letter] for letter in sequence])
    phase = 2 * np.pi * np.arange(len(sequence)) / PERIOD[kind]
    return float(np.abs((values * np.exp(1j * phase)).sum()) / len(sequence))


def element_pairs(ca, element_type, start, end, axes) -> dict:
    """Pairs of helices and strands that touch or follow each other.

    ``angle`` between their axes, ``distance`` between their centers,
    ``contacts`` (C-alpha pairs within 8 A), and ``sequential`` for two
    elements with only a loop between them.
    """
    close = distances(ca) <= CUTOFF
    structured = [index for index, kind in enumerate(element_type) if kind != 'L']
    rows = []
    for position, a in enumerate(structured):
        for b in structured[position + 1:]:
            count = int(close[start[a]:end[a], start[b]:end[b]].sum())
            sequential = b == structured[position + 1]
            if count == 0 and not sequential:
                continue
            centers = ca[start[a]:end[a]].mean(axis=0) - ca[start[b]:end[b]].mean(axis=0)
            rows.append((a, b, angle(axes[a], axes[b]), float(np.linalg.norm(centers)), count, sequential))
    columns = list(zip(*rows)) if rows else [[]] * 6
    return dict(
        a=np.array(columns[0], dtype=int), b=np.array(columns[1], dtype=int),
        angle=np.array(columns[2], dtype=float), distance=np.array(columns[3], dtype=float),
        contacts=np.array(columns[4], dtype=int), sequential=np.array(columns[5], dtype=bool),
    )


def radius_of_gyration(ca) -> float:
    return float(np.sqrt(((ca - ca.mean(axis=0)) ** 2).sum(axis=1).mean()))


def contact_order(ca) -> float:
    """Relative contact order: mean sequence separation of the contacts over the length."""
    i, j = np.nonzero(np.triu(contact_map(ca)))
    return float((j - i).mean() / len(ca)) if len(i) else 0.0
