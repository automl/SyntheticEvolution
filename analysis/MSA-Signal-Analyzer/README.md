# MSA signal analyzer (e6)

Which signals of a real MSA does AlphaFold 3 read, and which of their
parameters control which structural feature? Each signal is recovered from
a real MSA, removed, and put back with chosen parameters; every prediction
is described by a feature cloud.

Design: `bachelorthesis-docs/experiments/e6_MSA_signal_analysis/report.md`.
Implementation plan and status: `plan.md` in the same folder.

Run everything from the repository root. The folder name has a hyphen, so
modules are started with `python -m` and import each other relatively.

## Modules

| Module | What it does |
| --- | --- |
| `a3m.py` | The MSA as AF3 reads it: aligned residues and deletion counts, Neff, subsampling |
| `af3_input.py` | An MSA and a seed as AF3 input JSON |
| `features/` | The analyzer: one prediction in, one feature cloud out; and the 11 differences between two clouds |
| `signals/` | One module `sNN_<name>.py` per signal with `PARAMETERS`, `recover`, `remove`, `inject`; `Joint` makes one space of several (see `signals/__init__.py`) |
| `config.py` | The YAML config of a run, its run directory and fingerprint |
| `scoring.py` | Noise unit, quality pattern, and the number a trial reports |
| `trial.py` | One point of a problem: inject, predict, analyze, score |
| `proposer.py` | The sampling rule, and its wrapper for the NePS runtime |

All eleven signals of the report are built: `covariation` (1),
`conservation` (2), `class_tolerance` (3), `gaps` (4), `deletions` (5),
`periodicity` (6), `pair_chemistry` (7), `backbone` (8), `motifs` (9),
`stripes` (10) and `subfamilies` (11). Each gives the real MSA back exactly
at its real parameters. What each parameter does, and how the spaces differ
from the first draft, is in section 3.3 of the report. A new file
`signals/sNN_<name>.py` with the four names is a new signal.

## Stages

A problem is one signal space on one target. All stages take the same config.

```bash
# 0  local: writes targets.csv into the e6 folder of the thesis repo
python -m analysis.MSA-Signal-Analyzer.select_targets

# 1  CPU: real MSA, context and one baseline per signal, into <run>/prepare/
python -m analysis.MSA-Signal-Analyzer.prepare --config <yaml>

# 2  Helix, one GPU job per target: reference predictions, noise unit, depth series
python -m analysis.MSA-Signal-Analyzer.submit --config <yaml> --stage references

# 3  Helix, a Slurm array of controllers over all problems.
#    --after queues it behind the references job, so both can be submitted in a row.
python -m analysis.MSA-Signal-Analyzer.submit --config <yaml> --stage explore [--after <job>]

#    Helix, inside a job: compact results next to the config
python -m analysis.MSA-Signal-Analyzer.export --config <yaml> [--include-archives]

# 4, 5  local, on the export: effects and claims, then which signals are entangled
python -m analysis.MSA-Signal-Analyzer.analyze <results>
python -m analysis.MSA-Signal-Analyzer.derive_groups <results>

# 6  Helix, a Slurm array: the points behind every effect that passed, nine predictions each.
#    Needs the export and the analysis next to the config. Then export and analyze again.
python -m analysis.MSA-Signal-Analyzer.submit --config <yaml> --stage confirm
```

The submit script checks the config and the environment, asks before
resuming, and queues `hpo/slurm/controller.slurm`. Submitting a stage again
resumes it: finished reference sets and finished trials are not repeated.
`run_references`, `run_explore` and `run_confirm` are what the jobs start;
do not run them directly on Helix.

Joint spaces: `derive_groups` prints a `joint` list. With it in the config,
stages 1 to 3 run again and add one problem per joint space and target
(named `<target>__<signal>+<signal>`).

The feature cloud of any single prediction (a model.cif, an AF3 output
directory or its archive):

```bash
python -m analysis.MSA-Signal-Analyzer.features.analyzer <source> [-o cloud.npz]
```

Config: `bachelorthesis-docs/experiments/e6_MSA_signal_analysis/config.yaml`
has every key with a comment.

## Requirements

- The controller environment: NePS 0.16.0 (as for the HPO runs), biopython,
  and `mkdssp` next to its Python.
- Pin `dssp=4.5.5` (`conda install -c conda-forge dssp=4.5.5`). Version
  4.6.1 was 5 to 10 times slower per model here, and the analyzer calls it
  six times per prediction.
- On Helix, 4.5.5 does not install into the controller environment (icu
  conflict). It is in its own environment, `~/.conda/envs/dssp`, and linked:
  `~/.conda/envs/controller/bin/mkdssp -> ~/.conda/envs/dssp/bin/mkdssp`.

## Tests

```bash
conda-mamba/envs/synEvo/bin/python -m pytest analysis/MSA-Signal-Analyzer/tests       # without NePS
conda-mamba/envs/controller/bin/python -m pytest analysis/MSA-Signal-Analyzer/tests   # everything
```

No cluster needed: AF3 is replaced by a stand-in that copies real
predictions from the thesis repo. The tests skip themselves where a file of
that repo is missing. The exploration tests need NePS, so Python 3.10 or
newer: the local `controller` environment (Python 3.11, NePS 0.16.0, torch
2.5.1 CPU) has it; the `synEvo` environment (Python 3.9) skips them.
