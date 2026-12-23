"""Queue the reference runs (stage 2) or the exploration controllers (stage 3) on Helix.

    python -m analysis.MSA-Signal-Analyzer.submit --config <yaml> --stage references|explore|confirm [--after <job>]

Like ``hpo.submit_neps_hpo``: checks the config and the environment before
anything waits in the queue, asks before resuming an existing run, then
submits ``hpo/slurm/controller.slurm``. The references are a Slurm array
with one job per target; the exploration and the confirm stage are arrays
of ``controller.count`` controllers. ``--after`` queues the exploration
behind the references job, so both can be submitted in a row.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from hpo.pipeline import environment, signals
from hpo.pipeline.run import ROOT, check_existing_run, command, repo_path

from . import config as configuration, run_confirm

MODULES = dict(references='analysis.MSA-Signal-Analyzer.run_references',
               explore='analysis.MSA-Signal-Analyzer.run_explore',
               confirm='analysis.MSA-Signal-Analyzer.run_confirm')


def problems_with(config: dict, stage: str, root: Path, after=None) -> list:
    """Everything that would make the job fail, found before it is queued."""
    # The HPO check covers the interpreter, the AF3 model and module, and NePS for the exploration.
    found = environment.check_environment(
        dict(config, generators={}, extraction={}, neps_python=config['controller_python']),
        'neps' if stage == 'explore' else 'standalone')
    python = repo_path(config['controller_python'])
    if python.is_file() and not (python.parent / 'mkdssp').is_file():
        found.append(f'mkdssp is not installed next to {python}: conda install -c conda-forge dssp=4.5.5')
    for target in config['targets']:
        if not (root / 'prepare' / target['id'] / 'recovered.json').is_file():
            found.append(f"{target['id']} is not prepared in {root / 'prepare'}: run prepare first")
        elif stage != 'references' and after is None and not (root / 'references' / target['id'] / 'reference.json').is_file():
            found.append(f"{target['id']} has no reference in {root / 'references'}: run the references first")
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--config', required=True)
    parser.add_argument('--stage', required=True, choices=sorted(MODULES))
    parser.add_argument('--after', help='start only when this Slurm job has ended (the references job)')
    args = parser.parse_args(argv)
    config = configuration.load(args.config, to_run=True)
    root = configuration.run_root(config)
    try:
        existing = check_existing_run(root, configuration.fingerprint(config))
    except ValueError as error:
        raise SystemExit(f'Submission cancelled: {error}') from error
    found = problems_with(config, args.stage, root, args.after)
    if found:
        raise SystemExit(f'Submission cancelled: {len(found)} problem(s):\n'
                         + '\n'.join(f'  - {problem}' for problem in found))
    if args.stage == 'confirm':
        run_confirm.points_of(args.config)      # stops here if analyze has not listed any
    started = (root / dict(references='references', explore='problems', confirm='none')[args.stage]).is_dir()
    if existing and started:
        answer = input(f'The {args.stage} stage of this run has already started. Resume it? [y/N] ')
        if answer.strip().lower() not in {'y', 'yes'}:
            raise SystemExit('Submission cancelled.')

    logs = root / 'controller_logs'
    logs.mkdir(parents=True, exist_ok=True)
    resources = config['controller']
    count = len(config['targets']) if args.stage == 'references' else resources.get('count', 1)
    log_name = f'{args.stage}_' + ('%A_%a' if count > 1 else '%j')
    submission = [
        'sbatch', '--parsable',
        '--job-name=msa-signals',
        '--chdir=' + str(ROOT),
        '--nodes=1', '--ntasks=1',
        '--partition=' + resources['partition'],
        '--time=' + resources['time'],
        '--cpus-per-task=' + str(resources['cpus']),
        '--mem=' + resources['memory'],
        '--gres=' + resources['gres'],
        '--output=' + str(logs / (log_name + '.out')),
        '--error=' + str(logs / (log_name + '.err')),
        # SIGUSR1 shortly before the time limit, to stop the running trial cleanly.
        signals.SBATCH_SIGNAL,
    ]
    if count > 1:
        submission.append(f'--array=0-{count - 1}')
    if args.after:
        # afterany: if the references did not finish, the controllers say so and stop.
        submission.append(f'--dependency=afterany:{args.after}')
    submission += [str(ROOT / 'hpo/slurm/controller.slurm'), config['module'],
                   str(repo_path(config['controller_python'])), MODULES[args.stage], str(repo_path(args.config))]
    print(command(submission))


if __name__ == '__main__':
    main()
