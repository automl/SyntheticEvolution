# SHS hyperparameter search on Helix

Searches the parameters of the synthetic MSA generator (SHS) with NePS. Each
trial generates an MSA for every RNA or protein chain of a dataset, predicts
the structure with AlphaFold 3, extracts the pairs (RNA: base pairs with DSSR;
protein: C-alpha contacts with Biopython) and scores them against the target
pairs. The trial loss is the mean per-entry loss.

```text
NePS samples a config → SHS generator → AlphaFold 3 → DSSR / contacts → F1 / WL / TM loss → NePS
```

## Entry points

Run from the repository root with the controller environment
(`~/.conda/envs/controller/bin/python`).

| Command | What it does |
| --- | --- |
| `python -m hpo.submit_standalone_trial --config <yaml>` | Submit one controller job that evaluates the `fixed` parameters of each generator once, or every trial in `trials`. |
| `python -m hpo.submit_neps_hpo --config <yaml>` | Submit `controller.count` NePS controllers (a Slurm array). |
| `python -m hpo.run_standalone_trial --config <yaml> [--validate-only]` | Run a standalone run inside an existing allocation; `--validate-only` only prints the parsed dataset. |
| `python -m hpo.run_neps_hpo --config <yaml>` | Run one NePS controller inside an existing allocation. |
| `python -m hpo.export_results --config <yaml> [--include-archives]` | Copy the trajectory configs (check run: every finished trial) into `results/` next to the config, for `analysis/`. |
| `python -m hpo.export_results --config <yaml> --prune [--dry-run]` | After a run: delete the archives of configs that are neither on the trajectory nor in the top `keep_top_k`. |
| `python -m hpo.make_checks <results> [--heldout <csv>]` | Locally, after an export: write a check run for the best configs (see below). |

The submit scripts check the config and the environment (interpreters and
their packages, DSSR, USalign, AF3 models and module) and report every problem before
anything waits in the queue. They ask before resuming an existing run;
`submit_neps_hpo` also refuses a run stopped by the failure limit. Jobs run
`hpo/slurm/controller.slurm`, which loads the AF3 module and starts the
controller. Analysis of an export: `python -m analysis.analyze_results <results>`.

## Configuration

Start from [examples/helix.example.yaml](examples/helix.example.yaml); every
setting is commented there.

- **`run_name`:** the run directory `<workspace>/shs_hpo/<run_name>/`. The
  fingerprint covers the dataset, scientific settings and the pipeline and
  generator code; if one of them changes, a run cannot be resumed and needs a
  new name. Resources, timeouts, `evaluations`, `ignore_errors`, `storage`
  and `failures` may change.
- **`evaluations`:** NePS counts it **per controller**: a run with
  `controller.count: 4` evaluates up to 4 × `evaluations` configs, and every
  resubmission adds that again. Leave it out to evaluate as many configs as fit
  into `controller.time`.
- **`generators`, `optimize`:** one SHS generator per chain type (`rna`,
  `protein`), each with its `python`, `fixed` and `search`. Each dataset chain
  uses the generator of its `type`. Only the generator named by `optimize` is
  searched (both together would need too many hyperparameters): NePS samples
  its `search`, every other generator and standalone trials use `fixed` and
  the generator defaults. Trial parameters are saved per chain type, e.g.
  `{"rna": {...}}`.
- **`trials`** (standalone only, optional): named trials that run one after
  another in one job with one AF3 worker, each with `parameters` over the
  `fixed` values of the optimized generator and optionally its own `shs_seed` /
  `af3_seed`, and optionally a `control` (see Check runs). Other keys are kept for analysis. Not part of the fingerprint:
  trials can be added and the run resubmitted. A failed trial does not stop the
  others.
- **`extraction`:** `dssr` and `dssr_timeout_seconds` for RNA chains, and
  optional `protein` settings (`atom`, `cutoff`, `min_separation`) for contacts.
  Protein extraction needs `biopython` and `numpy` in the controller
  environment.
- **Dataset CSV:** one row per chain with `id,chain_id,type,sequence,pairs`;
  `type` (`rna` or `protein`) defaults to `rna` and `chain_id` to `A`. Complexes
  (several chains per `id`) are not supported yet. Task directories and
  archives are named `rna_<index>` for every chain type.
- **`ignore_errors: true`:** NePS keeps sampling when a trial fails. A failed
  trial gets the worst loss (1.0), so the optimizer avoids its region.
- **`failures`:** the failure limit (default: stop when more than 20% of the
  last 50 finished trials failed, after at least 5).
- **`storage`:** `scratch` (default `/dev/shm`), `keep_artifacts`
  (`all`, the default, or `trajectory`) and `keep_top_k` (default 5).
- **`scoring_objective`:** `f1` (default), `f1_soft` (F1 with partial credit
  for pairs slipped by 1–3 nucleotides: 0.75 / 0.5 / 0.25), `f1_weighted` (F1 with one
  weight per target pair, from the dataset's `pair_weights`; see Scoring), `wl`
  (Weisfeiler-Lehman graph kernel, `wl_iterations`), `tm` (1 − TM-score of
  the AF3 model against the entry's `reference` structure; see Scoring) or
  `lddt` (1 − lDDT-Cα against the `reference`; see Scoring).
- **`af3_timeout_seconds`:** per RNA. One AF3 worker per controller loads and
  compiles the model once and predicts the RNAs of every trial.
- **`af3_buckets`:** optional token sizes AF3 pads to (default: AF3's, from
  256). Small buckets speed up short RNAs but change the predictions like a
  different seed, so they are part of the fingerprint; every bucket the
  dataset uses is compiled once per controller (~25 s).
- **`af3_msa_search: true`** (protein only, standalone runs): no generator.
  AF3's data pipeline searches the AF3 module's databases
  (`$ALPHAFOLD_DATABASES`: UniRef90, MGnify, small BFD, UniProt) for the real
  MSA, templates off. jackhmmer uses `controller.cpus` / 4 per database and
  writes its temporary files to `storage.scratch` (RAM), so give the job more
  CPUs and memory (e1.4: 32 CPUs, 64G).

## Check runs

A check run tests whether the best configs of an HPO run hold up. Its loss is
the minimum of many single-seed losses and therefore optimistic.
`make_checks` reads an export and writes `checks/config.yaml` (a standalone
config with `trials`) and `checks/dataset/` next to `results/`:

- `c<id>_hpo`: each of the top `--top-n` configs (default 3) with the HPO seeds;
  reproduces the HPO loss with the same GPU type, AF3 module and buckets,
- `c<id>_s<seed>`: the same configs with `--seeds` new seed pairs (default 5),
- `nomsa_s<seed>`: baseline `N: 1` (only the query sequence, i.e. AF3 without MSA),
- `c<id>_shuffled_s<seed>`, `c<id>_decoy_s<seed>`, `c<id>_random_s<seed>`:
  negative controls of the best config, with its parameters (so the same depth
  `N`) and the same new seeds. Each must score clearly worse than the config;
  otherwise the config's score does not come from what the MSA encodes.

| `control` | What the trial changes |
| --- | --- |
| `shuffled_columns` | The generated MSA, then one random permutation of the column positions for all rows but the query: the rows no longer line up with the query. Each row keeps its residues; an insertion moves with the column it follows. |
| `decoy_contacts` | The generator gets the contacts mirrored along the sequence, `(i, j) → (L-1-j, L-1-i)`, with their strengths and mutation rates: same number and separations, wrong positions. Scoring uses the true pairs and reference. |
| `random_msa` | Every row but the query is random residues (no gaps or insertions). |

`control` is a key of a standalone trial and part of its signature. The
permutation and the random rows are drawn from the trial's `shs_seed`. The
archive's AF3 `data.json` (exported as `shs/rna_<index>/af3_input.json`) holds
the MSA AF3 got, and the exported generator request the mirrored contacts.
A mirrored contact map can resemble the true one (e.g. a symmetric fold); look
at it before reading a small decoy gap as a failed control.

Trial `parameters` apply to the optimized generator (`optimize`), like NePS's
sampled values; the other generators keep their `fixed` values. The written
config keeps the generators' `python` and `fixed` and drops every `search`.

The dataset holds the HPO training rows (`1_train.csv`, from
`run_metadata.json`, with their `chain_id` and `type`) and the optional held-out RNAs (`2_heldout.csv`). The
`input` written into the config is the Helix path `checks/dataset` next to the
HPO input (`--input` overrides it). The run is named `<HPO run name>-checks`
(`--run-name` overrides it: a check run that exists on Helix cannot be resumed
after a code change, like every run). Commit the check directory to the thesis
repo, pull it on Helix and submit the config with `submit_standalone_trial`.
After the run: `export_results --config checks/config.yaml`, then
`python -m analysis.analyze_checks checks/results` (see
`analysis/INPUT_CONTRACT.md`, "Check runs").

## Dataset

A CSV file, or a directory whose `*.csv` files are combined in name order.
Columns: `id` (unique), `sequence` (A, C, G, U) and at least one of

- `pairs`: the scoring targets as a JSON list of zero-based position pairs,
  e.g. `"[[0,14],[1,13]]"`; `[]` for no pairs. Reversed pairs and duplicates
  are normalized.
- `interactions`: `[[i, j, strength], ...]` with strengths in [0, 1], used by
  the generator. Without `pairs`, the pairs with a positive strength are the
  scoring targets.

Optional `mutation_rates`: one rate per position. Optional `pair_weights` (required by
`scoring_objective: f1_weighted`): `[[i, j, weight], ...]` with one positive weight for
every target pair, e.g. `"[[0,14,1.0],[1,13,4.0]]"`. Optional `reference` (required
by `scoring_objective: tm` and `lddt`): the reference structure (mmCIF or PDB) of the entry,
relative to the repository root like the config paths; the fingerprint covers
its content. Examples:
[examples/example_input.csv](examples/example_input.csv),
[examples/weighted_input.csv](examples/weighted_input.csv).

## Scoring

DSSR's full `pairs` list is used, including noncanonical pairs, mapped through
its nucleotide records (single chain A, residues 1..N, matching sequence).
F1 loss: `1 - 2TP / (2TP + FP + FN)`; both empty gives 0, exactly one empty
gives 1. Every RNA has equal weight. If extraction fails on one chain (e.g.
DSSR crashes on a tangled AF3 model), that chain is scored with loss 1.0 and
an `error` and the trial continues. Generator and AF3 failures fail the trial.

Weighted F1 (`f1_weighted`): the same counts, but every target pair carries its weight
from `pair_weights`. The weights are normalised to mean 1 per RNA, so a false pair costs
what an average target pair costs and the loss stays in [0, 1]; uniform weights give
exactly `f1`. It exists because pairs do not contribute equally to the 3D fold: per RNA the
change in TM-score tracks the recall of non-canonical tertiary pairs (rho +0.56 to +0.62)
and hardly that of stem pairs (+0.11), so an unweighted 2D score is nearly blind to 3D
quality (`../bachelor_thesis/experiments/rand_long/v2/eval_3d_pairtypes`).

TM-score (`tm`): USalign compares the AF3 model with the `reference` file
(`-TMscore 5`, normalized by the reference length; the first chain of each file
is used). Residues are matched by a sequence alignment, not by structure:
structural alignment would also match residues shifted along the sequence and
give a model with a register shift a TM-score near 1. So the reference may
number its residues differently or lack some, e.g. residues dropped for low
pLDDT. If a reference residue aligns to a different residue type, the reference
does not belong to the sequence and the trial fails. The contacts are still
extracted and stored. USalign must be built for Linux at `USalign/USalign`
(gitignored; the binary in `evaluation/USalign/` is for macOS), on Helix inside
a job:

```bash
mkdir -p USalign && g++ -O3 -ffast-math -o USalign/USalign evaluation/USalign/USalign.cpp
```

lDDT-Cα (`lddt`): compares the Cα distance matrices of the AF3 model and the
`reference`, without superposition (Mariani et al. 2013, as AlphaFold's
`lddt.py`). Every pair of reference Cα atoms closer than 15 Å counts; the score
is the fraction of the thresholds 0.5 / 1 / 2 / 4 Å that `|d_model − d_reference|`
stays under, over all pairs. The first chain of the reference is used, matched
to the sequence by residue number with one shift (PDB numbering may start
anywhere). Missing residues and residues without Cα (e.g. unresolved, or
dropped for low pLDDT) are not scored. If the numbers do not fit the sequence
with exactly one shift, residue types included, the trial fails.

## Storage

The workspace gets one archive per RNA (complete AF3 output incl. all samples,
the MSA, the generator's effective parameters and `dssr.json` or
`contacts.json`) and one trial
record; logs and temporary files stay in a per-trial scratch directory in RAM.
Details: [docs/storage_layout.md](docs/storage_layout.md).

- **`keep_artifacts: all`** keeps the archives of every config. Use it for
  scientific runs.
- **`keep_artifacts: trajectory`** keeps them only for configs on NePS's
  best-config trajectory or in the top `keep_top_k`; the others are pruned
  during the run and keep their `trial_result.json`. Failed trials are always
  kept.
- `/dev/shm` counts towards `controller.memory`.

## Failures, stops and restarts

- **Failed trial:** `artifacts/failure_report.json` holds the stage, RNA,
  error, signal and the end of each log. The controller logs one `ERROR` line
  per failure and a run summary at the end; the export copies all reports to
  `results/errors/` and warns.
- **Failure limit:** the first controller that sees the limit exceeded writes
  `STOPPED.json`; every controller reports its next trial as stopped and
  exits with code 3. To restart, rename the file as printed (`STOPPED-<n>.json`);
  the limit then counts only trials that finish later.
- **Time limit:** a controller does not start a trial that would not finish
  before its time limit (judged by its longest trial so far); it reports the
  sampled trial as stopped and exits with code 0.
- **Stop signal and `scancel`:** jobs get `SIGUSR1` shortly before their time
  limit (`signals.STOP_MARGIN_SECONDS`, 2 minutes). A trial still running then
  is stopped and reported as failed, and the controller exits with code 4.
  Finished AF3 predictions are kept.
- **Resume:** submitting the same config again resumes the run. A standalone
  run skips finished trials, reuses archives and only reruns what is missing; NePS never reruns
  a finished or failed trial.

## Tests

```bash
~/.conda/envs/synEvo/bin/python -m pytest hpo/tests
```

The tests need no cluster: Slurm, AF3 and DSSR are replaced. The generator CLI
tests run the real generator.
