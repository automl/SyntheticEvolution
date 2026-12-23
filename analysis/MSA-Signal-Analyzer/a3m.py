"""An MSA as AlphaFold 3 reads it: aligned residues and deletion counts.

AF3 (v3.0.1, ``data/msa.py`` and ``data/msa_features.py``) uses of an a3m row
only its uppercase letters and dashes, and the number of lowercase letters
before each of them. Lowercase identity and lowercase after the last column
are never seen. For a single chain it reads ``unpairedMsa`` only, drops rows
whose aligned part repeats an earlier row, and keeps the first rows up to its
MSA size. ``Msa.from_a3m`` does the same, so an ``Msa`` holds exactly the rows
the model gets.
"""
from __future__ import annotations

import gzip
import json
from dataclasses import dataclass

import numpy as np

AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'
GAP = ord('-')
# Rows AF3 keeps (its MSA size, query included).
AF3_MAX_ROWS = 16384

# Every amino acid is in exactly one class.
CLASSES = {
    'hydrophobic': 'ILVM',
    'aromatic': 'FWY',
    'small': 'AC',
    'polar': 'STNQ',
    'positive': 'KRH',
    'negative': 'DE',
    'glycine': 'G',
    'proline': 'P',
}
CLASS_OF = {letter: name for name, letters in CLASSES.items() for letter in letters}


@dataclass
class Msa:
    """Row 0 is the query. ``residues`` holds ASCII codes (uppercase or '-')."""
    residues: np.ndarray    # (rows, columns) uint8
    deletions: np.ndarray   # (rows, columns) uint16: lowercase letters before each column

    def __post_init__(self):
        if self.residues.shape != self.deletions.shape:
            raise ValueError('residues and deletions differ in shape')

    @property
    def query(self) -> str:
        return self.residues[0].tobytes().decode()

    @property
    def rows(self) -> int:
        return self.residues.shape[0]

    @property
    def columns(self) -> int:
        return self.residues.shape[1]

    def copy(self) -> 'Msa':
        return Msa(self.residues.copy(), self.deletions.copy())

    @classmethod
    def from_a3m(cls, text: str, max_rows: int = AF3_MAX_ROWS) -> 'Msa':
        sequences = [''.join(block.split('\n')[1:]) for block in text.split('>')[1:]]
        if not sequences:
            raise ValueError('The a3m holds no sequence')
        residues, deletions, seen = [], [], set()
        for sequence in sequences:
            codes = np.frombuffer(sequence.encode(), dtype=np.uint8)
            lower = (codes >= ord('a')) & (codes <= ord('z'))
            aligned = codes[~lower]
            key = aligned.tobytes()
            if key in seen:
                continue
            seen.add(key)
            before = np.cumsum(lower)[~lower]
            residues.append(aligned)
            deletions.append(np.diff(before, prepend=0))
            if len(residues) == max_rows:
                break
        if len({len(row) for row in residues}) != 1:
            raise ValueError('The a3m rows differ in their number of aligned columns')
        return cls(np.array(residues, dtype=np.uint8), np.array(deletions, dtype=np.uint16))

    @classmethod
    def from_af3_json(cls, path, max_rows: int = AF3_MAX_ROWS) -> 'Msa':
        """The unpaired MSA of the first protein chain of an AF3 ``_data.json`` (plain or .gz)."""
        opener = gzip.open if str(path).endswith('.gz') else open
        with opener(path, 'rt') as stream:
            data = json.load(stream)
        chains = [entry['protein'] for entry in data['sequences'] if 'protein' in entry]
        if len(chains) != 1:
            raise ValueError(f'{path} holds {len(chains)} protein chains, expected one')
        msa = cls.from_a3m(chains[0]['unpairedMsa'], max_rows)
        if msa.query != chains[0]['sequence']:
            raise ValueError(f'The first MSA row of {path} is not the query sequence')
        return msa

    def to_a3m(self, filler: str = 'a') -> str:
        """a3m text. Insertions are written as runs of ``filler``; AF3 only counts them."""
        if len(filler) != 1 or not filler.islower():
            raise ValueError('filler must be one lowercase letter')
        lines = []
        for index, (row, counts) in enumerate(zip(self.residues, self.deletions)):
            if counts.any():
                letters = row.tobytes().decode()
                sequence = ''.join(filler * count + letter for count, letter in zip(counts, letters))
            else:
                sequence = row.tobytes().decode()
            lines.append(('>query' if index == 0 else f'>row_{index}') + '\n' + sequence)
        return '\n'.join(lines) + '\n'

    def save(self, path) -> None:
        """Write the arrays (.npz). Reading a3m text back would drop rows an edit made equal."""
        np.savez_compressed(path, residues=self.residues, deletions=self.deletions)

    @classmethod
    def load(cls, path) -> 'Msa':
        with np.load(path) as data:
            return cls(data['residues'], data['deletions'])

    def subsample(self, rows: int, rng: np.random.Generator) -> 'Msa':
        """The query and ``rows - 1`` other rows chosen at random, in their original order."""
        if rows >= self.rows:
            return self.copy()
        keep = np.sort(rng.choice(np.arange(1, self.rows), size=max(rows - 1, 0), replace=False))
        keep = np.concatenate([[0], keep])
        return Msa(self.residues[keep], self.deletions[keep])

    def weights(self, identity: float = 0.8, rows=None, block: int = 1024) -> np.ndarray:
        """Per row 1 / (number of rows at least ``identity`` identical to it, itself included).

        ``rows`` restricts the result to these row indices (still counted against all rows).
        """
        rows = np.arange(self.rows) if rows is None else np.asarray(rows)
        symbols = [(self.residues == value).astype(np.float32) for value in np.unique(self.residues)]
        counts = np.zeros(len(rows))
        for start in range(0, len(rows), block):
            chosen = rows[start:start + block]
            same = sum(symbol[chosen] @ symbol.T for symbol in symbols)
            counts[start:start + block] = (same >= identity * self.columns - 1e-4).sum(axis=1)
        return 1.0 / counts

    def neff(self, identity: float = 0.8, sample=None, rng=None) -> float:
        """Effective number of sequences: the sum of the row weights.

        With ``sample`` it is estimated from that many random rows, which is
        much faster on a deep MSA and within a few percent.
        """
        if sample is None or sample >= self.rows:
            return float(self.weights(identity).sum())
        chosen = rng.choice(self.rows, size=sample, replace=False)
        return float(self.rows * self.weights(identity, rows=chosen).mean())


def frequencies(msa: Msa, weights: np.ndarray | None = None, with_query: bool = False) -> np.ndarray:
    """(columns, 20) frequency of each amino acid among the residues of a column.

    Gaps and other letters are left out. Columns without residues are all zero.
    """
    rows = slice(None) if with_query else slice(1, None)
    residues = msa.residues[rows]
    weights = np.ones(residues.shape[0]) if weights is None else weights[rows]
    counts = np.stack([((residues == ord(letter)) * weights[:, None]).sum(axis=0)
                       for letter in AMINO_ACIDS], axis=1)
    total = counts.sum(axis=1, keepdims=True)
    return np.divide(counts, total, out=np.zeros_like(counts), where=total > 0)
