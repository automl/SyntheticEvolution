"""Stage 0: choose the CASP 20 domains whose prediction relies most on the MSA.

    python -m analysis.MSA-Signal-Analyzer.select_targets [--output targets.csv]

Reads the TM-scores against the experimental structures from two existing
runs of the dataset: AF3 with the real MSA and AF3 without an MSA. The gain
is their difference. Writes the domains with the largest gain.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASP = ROOT.parent / 'bachelorthesis-docs/experiments/datasets/casp_20'
OUTPUT = ROOT.parent / 'bachelorthesis-docs/experiments/e6_MSA_signal_analysis/targets.csv'


def tm_scores(trial_result: Path) -> dict:
    return {score['id']: score['tm'] for score in json.loads(trial_result.read_text())['scores']}


def rank(casp: Path) -> list:
    """All domains with their two TM-scores and the gain, largest gain first."""
    real = tm_scores(casp / 'real_msa/results/trials/standalone_trial/trial_result.json')
    none = tm_scores(casp / 'screen/results/trials/nomsa/trial_result.json')
    rows = []
    for path in sorted((casp / 'dataset').glob('*.csv')):
        with open(path, newline='') as stream:
            for row in csv.DictReader(stream):
                rows.append(dict(
                    id=row['id'],
                    length=len(row['sequence']),
                    tm_real_msa=real[row['id']],
                    tm_no_msa=none[row['id']],
                    gain=round(real[row['id']] - none[row['id']], 4),
                    sequence=row['sequence'],
                ))
    return sorted(rows, key=lambda row: -row['gain'])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--casp', type=Path, default=CASP, help='the casp_20 dataset directory')
    parser.add_argument('--output', type=Path, default=OUTPUT)
    parser.add_argument('--count', type=int, default=5)
    parser.add_argument('--min-gain', type=float, default=0.3)
    args = parser.parse_args(argv)

    rows = rank(args.casp)
    chosen = [row for row in rows if row['gain'] >= args.min_gain][:args.count]
    for row in rows:
        mark = '*' if row in chosen else ' '
        print(f"{mark} {row['id']:12s} {row['length']:4d} residues   real MSA {row['tm_real_msa']:.3f}"
              f"   no MSA {row['tm_no_msa']:.3f}   gain {row['gain']:+.3f}")
    if len(chosen) < args.count:
        raise SystemExit(f'Only {len(chosen)} domains reach a gain of {args.min_gain}; nothing written.')
    with open(args.output, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(chosen[0]))
        writer.writeheader()
        writer.writerows(chosen)
    print(f'Wrote {len(chosen)} targets to {args.output}')


if __name__ == '__main__':
    main()
