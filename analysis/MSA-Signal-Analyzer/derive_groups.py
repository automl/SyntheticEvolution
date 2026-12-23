"""Stage 4: which signals are entangled. Runs locally on an export.

    python -m analysis.MSA-Signal-Analyzer.derive_groups <results directory>

Every prediction logged what each configured signal measures on its MSA
(the realized parameters). Signal A moves signal B when, over the trials of
A's space, one of B's numbers follows one of A's parameters (rank
correlation of at least 0.5 with the number of rows held fixed, since depth
moves most numbers too) and varies more between trials than between the
injection seeds of one trial. Problems with fewer than 30 trials are left
out: so few points correlate by chance. Signals that move each other form a
group; a group is to be explored jointly: all pairs, then triples, then the
whole.

Run ``analyze`` first: a joint space keeps, per signal, only the parameters
that passed for some category in the separate runs (the strongest one if
none did), at most ten in all.

Writes ``<results>/analysis/groups.json`` and prints its ``joint`` list in
the form the config takes. With it in the config, ``prepare``, the
references and the exploration run again and add the joint problems.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

from .trial import ROWS

CORRELATION = 0.5
MIN_TRIALS = 30


def partial_rank_correlation(x, y, fixed) -> float:
    """Spearman correlation of x and y with ``fixed`` held constant; 0 if one of them does not vary."""
    ranks = [rankdata(values) for values in (x, y, fixed)]
    design = np.column_stack([np.ones(len(x)), ranks[2]])
    left, right = (values - design @ np.linalg.lstsq(design, values, rcond=None)[0] for values in ranks[:2])
    scale = np.linalg.norm(left) * np.linalg.norm(right)
    return float(left @ right / scale) if scale > 1e-9 else 0.0


def movements(trials: list, signal: str) -> dict:
    """other signal -> its number that follows a parameter of ``signal`` most (None if none does)."""
    parameters = [key for key in trials[0]['parameters'] if key != ROWS]
    others = [name for name in trials[0]['runs'][0]['realized'] if name != signal]
    found = {}
    for other in others:
        best = None
        for key in trials[0]['runs'][0]['realized'][other]:
            # One value per injection seed; full replicates repeat an injection for every AF3 seed.
            per_trial = [list({run['injection']: run['realized'][other][key] for run in trial['runs']}.values())
                         for trial in trials]
            means = np.array([np.mean(values) for values in per_trial], dtype=float)
            within = float(np.sqrt(np.mean([np.var(values) for values in per_trial])))
            if np.isnan(means).any() or np.std(means) <= within:
                continue
            rows = [trial['parameters'][ROWS] for trial in trials]
            for parameter in parameters:
                rho = partial_rank_correlation([trial['parameters'][parameter] for trial in trials], means, rows)
                if abs(rho) >= CORRELATION and (best is None or abs(rho) > abs(best['rho'])):
                    best = dict(number=key, parameter=parameter, rho=round(rho, 3))
        found[other] = best
    return found


def groups(moves: dict) -> list:
    """Sets of signals connected by 'moves', in either direction."""
    linked = {name: {name} for signal, others in moves.items() for name in (signal, *others)}
    for signal, others in moves.items():
        for other, hit in others.items():
            if hit is not None:
                merged = linked[signal] | linked[other]
                for member in merged:
                    linked[member] = merged
    return sorted({tuple(sorted(group)) for group in linked.values() if len(group) > 1})


def joint_spaces(group) -> list:
    """All pairs, then all triples, ... then the whole group."""
    return [list(combination) for size in range(2, len(group) + 1)
            for combination in itertools.combinations(group, size)]


def kept_parameters(space: list, effects: list, limit: int = 10) -> dict:
    """signal -> the parameters it brings into a joint space, strongest first.

    ``effects``: the rows of ``effects.csv``. A parameter is kept when it
    passed anywhere; every signal keeps at least its strongest one. Above
    ``limit`` parameters in all, the weakest go first.
    """
    strength, passed = {}, set()
    for row in effects:
        key = row['signal'], row['parameter']
        if row['signal'] in space and row['parameter'] != ROWS:
            strength[key] = max(strength.get(key, 0.0), float(row['effect']))
            if row['passes'] == 'True':
                passed.add(key)
    ranked = {signal: sorted((key[1] for key in strength if key[0] == signal),
                             key=lambda name: -strength[signal, name]) for signal in space}
    kept = {signal: [name for index, name in enumerate(names) if index == 0 or (signal, name) in passed]
            for signal, names in ranked.items()}
    while sum(map(len, kept.values())) > limit:
        signal = min((signal for signal in kept if len(kept[signal]) > 1),
                     key=lambda signal: strength[signal, kept[signal][-1]])
        kept[signal].pop()
    return kept


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('results', type=Path)
    args = parser.parse_args(argv)
    per_signal = {}
    for directory in sorted((args.results / 'problems').iterdir()):
        target, signal = directory.name.split('__')
        if '+' in signal:       # a joint space; the groups come from the separate runs
            continue
        path = directory / 'trials.jsonl'
        trials = [json.loads(line) for line in path.read_text().splitlines()] if path.is_file() else []
        if len(trials) < MIN_TRIALS:
            print(f'{directory.name}: fewer than {MIN_TRIALS} trials, left out')
        else:
            per_signal.setdefault(signal, {})[target] = movements(trials, signal)
    # A moves B when it does so on any target.
    moves = {signal: {other: next((hit for hits in targets.values() if (hit := hits.get(other))), None)
                      for other in {name for hits in targets.values() for name in hits}}
             for signal, targets in per_signal.items()}
    found = groups(moves)
    output = args.results / 'analysis'
    joint = []
    if found:
        if not (output / 'effects.csv').is_file():
            raise SystemExit(f'No {output / "effects.csv"}: run analyze first; it says which parameters a joint space keeps.')
        with open(output / 'effects.csv', newline='') as stream:
            effects = list(csv.DictReader(stream))
        joint = [kept_parameters(space, effects) for group in found for space in joint_spaces(group)]
    output.mkdir(exist_ok=True)
    (output / 'groups.json').write_text(json.dumps(dict(
        moves=moves, per_target=per_signal, groups=[list(group) for group in found], joint=joint), indent=2))
    for signal, others in moves.items():
        for other, hit in others.items():
            print(f'{signal} -> {other}: ' + (f"moves {hit['number']} with {hit['parameter']} (rho {hit['rho']})"
                                             if hit else 'does not move it'))
    print('Groups: ' + (', '.join(' + '.join(group) for group in found) or 'none'))
    if joint:
        print('joint:\n' + '\n'.join(f'  - {json.dumps(kept)}' for kept in joint))


if __name__ == '__main__':
    main()
