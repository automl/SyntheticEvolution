"""Stage 5: what the trials of an export say. Runs locally.

    python -m analysis.MSA-Signal-Analyzer.analyze <results directory>

Per problem, a surrogate of the TM-score and of every category is fitted on
all trials. Each parameter is then read along a line through the real MSA:
that parameter varies, the others stay at their real values and the MSA at
its full depth. Along the part of the line where the fold is preserved:

- ``effect``: how far the specific response of a category moves, in noise units,
- ``uncertainty``: how sure the surrogate is there.

A parameter passes for a category on a target when the effect is above noise
and graded (report, section 6; depth is held fixed and the quality pattern
is already subtracted from the response). ``claims.csv`` counts the targets.

Without a surrogate, as rank correlations over the trials with the number
of rows held fixed:

- ``realized.csv``: which of the signal's own numbers, measured on the
  injected MSAs, follows which requested parameter;
- ``elements.csv``: which helix or strand of the reference prediction
  follows which parameter (its ends, its lDDT, whether it is found at all);
- ``bundles.csv``: categories and whole-prediction features that move
  together, so they are one effect and not several.

``confirm.json`` lists, for every parameter that passed, five points along
its line. The ``confirm`` stage predicts them with all nine replicates; once
they are exported, ``effects.csv`` says whether the measured points show the
effect too (``confirmed``).

Writes into ``<results>/analysis/``: the files above, ``effects.csv``,
``claims.csv``, one figure per problem and ``overview.png``.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from .derive_groups import partial_rank_correlation
from .features.categories import NAMES
from .proposer import GP, Space, relevance
from .signals import SEPARATOR
from .trial import MIN_ROWS, ROWS

ABOVE_NOISE = 2.0       # an effect counts from this many noise units
GRADED = 2.0            # and from this many times the surrogate's uncertainty
REPEATED = 3            # targets on which a parameter must pass to "control" a category
STEPS = 41
FOLLOWS = 0.5           # rank correlation from which an element is said to follow a parameter
TOGETHER = 0.8          # rank correlation from which two features count as one bundle
MIN_TRIALS = 10         # trials with the fold preserved that the rank correlations need
CONFIRM = 5             # points per passing parameter that the confirm stage predicts

# Colors: one series hue, its light step for the band, neutral inks (see the dataviz palette).
INK, SECONDARY, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
SERIES, BAND, POINT, LOST = '#257de0', '#cce3fd', '#9c9c9c', '#efefef'
SEQUENTIAL = ('#ffffff', '#cce3fd', '#84b9f3', '#338ced', '#1b64be', '#0e3d7e')


def read_problem(results: Path, name: str):
    """The trials of a problem with its space and the real point, or None without trials."""
    path = results / 'problems' / name / 'trials.jsonl'
    trials = [json.loads(line) for line in path.read_text().splitlines()] if path.is_file() else []
    if not trials:
        return None
    target, signal = name.split('__')
    recovered = json.loads((results / 'prepare' / target / 'recovered.json').read_text())
    parameters = recovered['signals'][signal]['parameters']
    bounds = {key: dict(lower=spec['lower'], upper=spec['upper']) for key, spec in parameters.items()}
    bounds[ROWS] = dict(lower=min(MIN_ROWS, recovered['rows']), upper=recovered['rows'], log=True)
    real = {**{key: spec['real'] for key, spec in parameters.items()}, ROWS: recovered['rows']}
    path = results / 'problems' / name / 'confirm.jsonl'
    confirm = [json.loads(line) for line in path.read_text().splitlines()] if path.is_file() else []
    return dict(name=name, target=target, signal=signal, trials=trials, space=Space(bounds), real=real,
                confirm=confirm)


def model(problem: dict, fold_tm: float) -> dict:
    """Fit the surrogates and read every parameter along its line through the real MSA."""
    space, trials = problem['space'], problem['trials']
    x = np.array([space.to_unit(trial['parameters']) for trial in trials])
    runs = np.array([len(trial['runs']) for trial in trials], dtype=float)
    fold = GP(x, np.array([trial['tm'] for trial in trials]))
    surrogates = {}
    for name in NAMES:
        values = np.array([np.nan if trial['mean'][name] is None else trial['mean'][name] for trial in trials])
        spread = np.array([trial['spread'][name] or 0.0 for trial in trials])
        known = ~np.isnan(values)
        if known.sum() >= 4:
            surrogates[name] = GP(x[known], values[known], spread[known] ** 2 / runs[known]), x[known], values[known]

    real = space.to_unit(problem['real'])
    grid = np.linspace(0, 1, STEPS)
    effects, lines = [], {}
    for index, parameter in enumerate(space.names):
        if parameter == ROWS:
            continue    # depth is the control, not a signal parameter
        points = np.tile(real, (STEPS, 1))
        points[:, index] = grid
        values = np.array([space.from_unit(point)[parameter] for point in points], dtype=float)
        tm, tm_sd = fold.predict(points)
        preserved = norm.cdf((tm - fold_tm) / np.maximum(tm_sd, 1e-9)) > 0.5
        lost = values[~preserved]
        lines[parameter] = dict(values=values, preserved=preserved, tm=(tm, tm_sd), categories={})
        # The measured points of this line, if the confirm stage has run.
        measured = [trial for trial in problem['confirm'] if trial['trial_id'].rsplit('_', 1)[0] == parameter]
        for name, (gp, _, _) in surrogates.items():
            mean, sd = gp.predict(points)
            lines[parameter]['categories'][name] = mean, sd
            inside = mean[preserved]
            effect = float(np.ptp(inside)) if len(inside) > 1 else 0.0
            uncertainty = float(sd[preserved].mean()) if len(inside) else float('nan')
            effects.append(dict(
                problem=problem['name'], target=problem['target'], signal=problem['signal'],
                parameter=parameter, category=name, trials=len(trials),
                effect=round(effect, 3), uncertainty=round(uncertainty, 3),
                direction=int(np.sign(inside[-1] - inside[0])) if len(inside) > 1 else 0,
                relevance=round(relevance(gp.theta)[index], 3),
                above_noise=effect >= ABOVE_NOISE, graded=effect >= GRADED * uncertainty,
                passes=effect >= ABOVE_NOISE and effect >= GRADED * uncertainty,
                confirmed=confirmed(measured, name),
                # Where along this parameter the fold is lost, if anywhere.
                fold_lost_from=float(lost.min()) if len(lost) else None,
                fold_lost_to=float(lost.max()) if len(lost) else None,
            ))
    return dict(effects=effects, lines=lines, surrogates=surrogates, x=x,
                tm=np.array([trial['tm'] for trial in trials]))


def confirmed(measured: list, category: str):
    """Whether the points measured along a line show the effect: None without points.

    The same two thresholds as for the surrogate, on the measured means and
    their standard errors.
    """
    values = [(trial['mean'][category], (trial['spread'][category] or 0.0) / np.sqrt(len(trial['runs'])))
              for trial in measured if trial['fold'] and trial['mean'][category] is not None]
    if len(values) < 2:
        return None
    means, errors = np.array(values).T
    return bool(np.ptp(means) >= ABOVE_NOISE and np.ptp(means) >= GRADED * np.sqrt(np.mean(errors ** 2)))


def confirm_points(problem: dict, fitted: dict) -> list:
    """Per parameter that passed for a category: CONFIRM points along its line where the fold holds."""
    points = []
    for parameter in sorted({row['parameter'] for row in fitted['effects'] if row['passes']}):
        line = fitted['lines'][parameter]
        inside = line['values'][line['preserved']]
        for index, value in enumerate(np.linspace(inside.min(), inside.max(), CONFIRM)):
            points.append(dict(name=f'{parameter}_{index}', parameters={**problem['real'], parameter: float(value)}))
    return points


def trial_tables(problem: dict, fold_tm: float) -> dict:
    """``realized``, ``elements`` and ``bundles`` of a problem (see the module text)."""
    trials = problem['trials']
    parameters = [key for key in trials[0]['parameters'] if key != ROWS]

    def follows(trials, parameter, values):
        return partial_rank_correlation([trial['parameters'][parameter] for trial in trials], values,
                                        [trial['parameters'][ROWS] for trial in trials])

    realized = []
    for parameter in parameters:
        # In a joint space the parameter says which signal it belongs to.
        signal = parameter.rpartition(SEPARATOR)[0] or problem['signal']
        for number in trials[0]['runs'][0]['realized'].get(signal, {}):
            values = [np.mean([run['realized'][signal][number] for run in trial['runs']]) for trial in trials]
            realized.append(dict(problem=problem['name'], parameter=parameter, number=number,
                                 rho=round(follows(trials, parameter, values), 3)))

    kept = [trial for trial in trials if trial['tm'] >= fold_tm]
    elements, bundles = [], []
    if len(kept) < MIN_TRIALS:
        return dict(realized=realized, elements=elements, bundles=bundles)

    # Older exports have no element rows.
    for index, (kind, start, end, *_) in enumerate(kept[0]['runs'][0].get('elements', [])):
        # Per trial its runs (three or nine): [start, end, lDDT], the first two NaN where the element is not found.
        rows = [np.array([run['elements'][index][3:] for run in trial['runs']], dtype=float) for trial in kept]
        found = np.array([(~np.isnan(runs[:, 0])).mean() for runs in rows])
        measures = dict(found=found, lddt=np.array([runs[:, 2].mean() for runs in rows]))
        if found.all():
            measures.update(start=np.array([np.nanmean(runs[:, 0]) for runs in rows]) - start,
                            end=np.array([np.nanmean(runs[:, 1]) for runs in rows]) - end)
        for parameter in parameters:
            order = np.argsort([trial['parameters'][parameter] for trial in kept])
            third = max(len(kept) // 3, 1)
            for measure, values in measures.items():
                rho = follows(kept, parameter, values)
                if abs(rho) >= FOLLOWS:
                    elements.append(dict(
                        problem=problem['name'], parameter=parameter, element=f'{kind}{start + 1}-{end}',
                        measure=measure, rho=round(rho, 3),
                        # The measure in the third of the trials with the lowest and the highest parameter.
                        low=round(float(values[order[:third]].mean()), 3),
                        high=round(float(values[order[-third:]].mean()), 3)))

    features = {name: [np.nan if trial['mean'][name] is None else trial['mean'][name] for trial in kept]
                for name in NAMES}
    for key, value in kept[0]['runs'][0]['whole'].items():
        if isinstance(value, (int, float)):
            features[key] = [np.mean([run['whole'].get(key, np.nan) for run in trial['runs']]) for trial in kept]
    features = {name: np.array(values, dtype=float) for name, values in features.items()}
    names = [name for name, values in features.items() if not np.isnan(values).any() and np.ptp(values) > 0]
    for index, first in enumerate(names):
        for second in names[index + 1:]:
            rho = partial_rank_correlation(features[first], features[second], np.ones(len(kept)))
            if abs(rho) >= TOGETHER:
                bundles.append(dict(problem=problem['name'], first=first, second=second, rho=round(rho, 3)))
    return dict(realized=realized, elements=elements, bundles=bundles)


def claims(effects: list) -> list:
    """Per signal parameter and category: on how many targets it passes, and what may be said."""
    groups = {}
    for row in effects:
        groups.setdefault((row['signal'], row['parameter'], row['category']), []).append(row)
    table = []
    for (signal, parameter, category), rows in sorted(groups.items()):
        passing = [row['target'] for row in rows if row['passes']]
        claim = 'controls' if len(passing) >= REPEATED else ('protein-specific' if passing else 'not shown')
        table.append(dict(signal=signal, parameter=parameter, category=category, targets=len(rows),
                          passing=len(passing), claim=claim, passing_targets=' '.join(sorted(passing)),
                          # Of the passing targets, those whose measured points show the effect too.
                          confirmed=sum(bool(row['confirmed']) for row in rows if row['passes'])))
    return table


def write_csv(path: Path, rows: list) -> None:
    with open(path, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _style(axis):
    axis.tick_params(colors=SECONDARY, labelsize=7, length=2)
    for side in ('top', 'right'):
        axis.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        axis.spines[side].set_color(AXIS)
    axis.grid(True, color=GRID, linewidth=0.5)
    axis.set_axisbelow(True)


def plot_problem(problem: dict, fitted: dict, path: Path) -> None:
    """Small multiples: one row per category (and the TM-score), one column per parameter."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    space, lines = problem['space'], fitted['lines']
    rows = ['tm'] + [name for name in NAMES if name in fitted['surrogates']]
    figure, axes = plt.subplots(len(rows), len(lines), figsize=(2.3 * len(lines) + 0.8, 1.35 * len(rows) + 1.0),
                                squeeze=False, sharex='col', sharey='row')
    for column, (parameter, line) in enumerate(lines.items()):
        index = space.names.index(parameter)
        values, preserved = line['values'], line['preserved']
        for row, name in enumerate(rows):
            axis = axes[row][column]
            _style(axis)
            # Where the fold is lost, the categories are not comparable.
            for start in np.flatnonzero(~preserved):
                half = (values[1] - values[0]) / 2
                axis.axvspan(values[start] - half, values[start] + half, color=LOST, linewidth=0, zorder=0)
            if name == 'tm':
                (mean, sd), dots_x, dots_y = line['tm'], fitted['x'], fitted['tm']
            else:
                mean, sd = line['categories'][name]
                _, dots_x, dots_y = fitted['surrogates'][name]
            scale = space.bounds[parameter]
            axis.scatter(scale['lower'] + dots_x[:, index] * (scale['upper'] - scale['lower']), dots_y,
                         s=5, color=POINT, alpha=0.5, linewidths=0, zorder=2)
            axis.fill_between(values, mean - sd, mean + sd, color=BAND, linewidth=0, zorder=1)
            axis.plot(values, mean, color=SERIES, linewidth=1.6, zorder=3)
            axis.axvline(problem['real'][parameter], color=SECONDARY, linewidth=0.8, linestyle=(0, (2, 2)), zorder=1)
            if column == 0:
                axis.set_ylabel('TM-score' if name == 'tm' else name.replace('_', ' '), fontsize=8, color=INK)
            if row == len(rows) - 1:
                axis.set_xlabel(parameter.replace('_', ' '), fontsize=8, color=INK)
    figure.suptitle(f"{problem['target']}: {problem['signal'].replace('_', ' ')}, {len(problem['trials'])} trials",
                    x=0.01, ha='left', fontsize=11, color=INK)
    figure.text(0.01, 1 - 0.55 / figure.get_figheight(), (
        'Blue: surrogate along one parameter, the others at their real values (dashed) and the MSA at full depth; '
        'band: its uncertainty. Grey dots: all trials. Grey areas: fold lost. '
        'Categories in noise units, quality pattern subtracted.'), fontsize=7, color=SECONDARY, ha='left', va='top', wrap=True)
    figure.tight_layout(rect=(0, 0, 1, 1 - 0.8 / figure.get_figheight()))
    figure.savefig(path, dpi=150)
    plt.close(figure)


def plot_overview(table: list, path: Path) -> None:
    """Heatmap: on how many targets each signal parameter passes for each category."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    rows = sorted({(row['signal'], row['parameter']) for row in table})
    columns = [name for name in NAMES if any(row['category'] == name for row in table)]
    counts = np.zeros((len(rows), len(columns)))
    targets = max(row['targets'] for row in table)
    for row in table:
        counts[rows.index((row['signal'], row['parameter'])), columns.index(row['category'])] = row['passing']
    figure, axis = plt.subplots(figsize=(0.75 * len(columns) + 3.2, 0.36 * len(rows) + 1.6))
    axis.imshow(counts, cmap=LinearSegmentedColormap.from_list('blue', SEQUENTIAL), vmin=0, vmax=max(targets, 1),
                aspect='auto')
    # A surface-colored gap between the cells.
    axis.set_xticks(np.arange(len(columns) + 1) - 0.5, minor=True)
    axis.set_yticks(np.arange(len(rows) + 1) - 0.5, minor=True)
    axis.grid(which='minor', color='white', linewidth=2)
    axis.tick_params(which='both', length=0, colors=SECONDARY, labelsize=8)
    axis.set_xticks(range(len(columns)))
    axis.set_xticklabels([name.replace('_', ' ') for name in columns], rotation=35, ha='right')
    axis.set_yticks(range(len(rows)))
    axis.set_yticklabels([f"{signal.replace('_', ' ')}: {parameter.replace('_', ' ')}" for signal, parameter in rows])
    for (i, j), value in np.ndenumerate(counts):
        axis.text(j, i, int(value), ha='center', va='center', fontsize=8,
                  color='white' if value > 0.6 * max(targets, 1) else INK)
    for spine in axis.spines.values():
        spine.set_visible(False)
    axis.set_title(f'Targets (of {targets}) on which a signal parameter moves a category\n'
                   f'above noise and graded; {REPEATED} or more is "controls"',
                   loc='left', fontsize=10, color=INK)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('results', type=Path)
    parser.add_argument('--no-figures', action='store_true')
    args = parser.parse_args(argv)
    metadata = args.results / 'run_metadata.json'
    fold_tm = json.loads(metadata.read_text())['config'].get('fold_tm', 0.5) if metadata.is_file() else 0.5
    output = args.results / 'analysis'
    output.mkdir(exist_ok=True)
    effects, tables, confirm = [], dict(realized=[], elements=[], bundles=[]), {}
    for directory in sorted((args.results / 'problems').iterdir()):
        problem = read_problem(args.results, directory.name)
        if problem is None or len(problem['trials']) < len(problem['space']) + 2:
            print(f'{directory.name}: too few trials, skipped')
            continue
        fitted = model(problem, fold_tm)
        effects += fitted['effects']
        for name, rows in trial_tables(problem, fold_tm).items():
            tables[name] += rows
        confirm[problem['name']] = confirm_points(problem, fitted)
        passing = sum(row['passes'] for row in fitted['effects'])
        print(f"{problem['name']}: {len(problem['trials'])} trials, {passing} parameter-category pairs pass")
        if not args.no_figures:
            plot_problem(problem, fitted, output / f"{problem['name']}.png")
    if not effects:
        raise SystemExit('No problem with enough trials.')
    table = claims(effects)
    write_csv(output / 'effects.csv', effects)
    write_csv(output / 'claims.csv', table)
    for name, rows in tables.items():
        if rows:
            write_csv(output / f'{name}.csv', rows)
    (output / 'confirm.json').write_text(json.dumps({name: points for name, points in confirm.items() if points},
                                                    indent=2))
    if not args.no_figures:
        plot_overview(table, output / 'overview.png')
    for claim in ('controls', 'protein-specific'):
        for row in table:
            if row['claim'] == claim:
                print(f"{claim}: {row['signal']}.{row['parameter']} -> {row['category']} "
                      f"({row['passing']} of {row['targets']} targets)")
    print(f'Wrote {output}')


if __name__ == '__main__':
    main()
