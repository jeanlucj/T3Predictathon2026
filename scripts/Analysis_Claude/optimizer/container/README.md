# `container/` — the Apptainer image, and submitting jobs that use it

The files here group into eight jobs, below. Nothing is optional scaffolding: every one of them
is referenced from somewhere else in the tree.

**Build the image.**

| file | what it is |
|---|---|
| `optimizer.def` | the recipe. R pinned to 4.5.3 to match SciNet's `r/4.5.3` module, so the container route and the module fallback run the same R and switching between them cannot itself move a result. |
| `build.sh` | builds `optimizer.sif` from it. Needs a Linux host with Apptainer — a BioHPC Rocky 9 machine or a SciNet **compute** node. There is no native macOS build. |

The `.sif` is deliberately untracked (`.gitignore`): the recipe travels by `git pull`, the 1–2 GB
image does not.

**Run one script inside it.**

| file | what it is |
|---|---|
| `run_in_container.sh` | `exec <script>` runs any of the optimizer's scripts inside the image; `shell` gives you interactive R there. It does `cd $REPO && Rscript $*`, so paths are given relative to the optimizer root: `exec tools/watch_workers.R`. |
| `lib_apptainer.sh` | puts `apptainer` on `PATH`, loading the module if that is what it takes. Sourced by the others. |

**Submit the optimizer.**

| file | what it is |
|---|---|
| `t3opt_ceres.sh` | the `sbatch` script: one node, node-local store, `tools/watch_memory.sh` alongside the workers. |
| `lib_submit.sh` | the submission mechanism. Source it, call `submit_optimizer`. |
| `submit.local.sh.example` | copy to `submit.local.sh` (untracked) and fill in **your** account, `/project` paths and node sizing. Values only; the logic stays in the tracked files, so `git pull` never conflicts. |
| `settings.local.R.scinet` | copy to `../settings.local.R`. The Ceres values for the store and cache paths, and the guards that keep the store off network storage. |

**Prepare the indices** — run once before a long optimization.

| file | what it is |
|---|---|
| `prepare_ceres.sh` | the `sbatch` script for `tools/prepare_indices.R`. Light: it fetches accession name lists, never a dosage matrix, so it is network-bound and the wall clock is the only real constraint. |
| `submit_prepare.sh` | queues it. Arguments after `--` reach the R script (`-- --only=projects` is the one-minute version). |

Filling the `project -> accessions` and `trial -> accessions` maps removes the BrAPI
relationship wizard from every evaluation — one such call measured 440 s of a 795 s
evaluation. The job is safe to lose: every fetch is cached as it completes and synced to the
durable backup every 100 keys, so resubmitting after a wall-clock kill skips what is done.

**Submit the held-out test** — after an optimization, to find out whether it helped.

| file | what it is |
|---|---|
| `holdout_ceres.sh` | the `sbatch` script for `dev/run_holdout.sh`. Sized like the optimizer's job, not the diagnostic's: every cell of the (configuration x trial) grid is a real evaluation. |
| `submit_holdout.sh` | queues it. Arguments after `--` reach the R script — `-- --trials=<ids>` is required. |

**Submit several optimizations in sequence** — one allocation, several target domains, each
followed by its own held-out test.

| file | what it is |
|---|---|
| `t3multi_ceres.sh` | the `sbatch` script and the driver. For each row of `../multiple_settings.R`: launch the workers with `OPTIMIZER_DOMAIN_SETTINGS` set to that row's settings file, let them run for that row's days, stop them, then run `dev/run_holdout.sh` on that row's holdouts. Measures its own remaining wall clock before each setting and shortens or stops rather than being cut off mid-test. |
| `lib_submit_multiple.sh` | the submission mechanism. Source it, call `submit_multiple`. Reuses `lib_submit.sh`'s `_renviron_get`. |
| `submit_multiple.local.sh.example` | copy to `submit_multiple.local.sh` (untracked). Values only, like `submit.local.sh.example`. |
| `submit_reference.sh` | a REFERENCE-ONLY campaign: the same driver with `OPTIMIZER_REFERENCE_ONLY=1`, `MULTI_SKIP_HOLDOUT=1` and its own plan, for domains whose randomly-drawn population is too thin to estimate `sd_config` from (SEARCH_ALGORITHM §11). `--check` runs the preflight alone and names which of the four GITIGNORED prerequisites is missing — `submit_multiple.local.sh`, `optimizer.sif`, the `settings.local.*.R` the plan names, `.Renviron` — since a fresh cluster checkout has none of them and each fails as "nothing happened". `--init` writes a starter plan. Computes `--time` from the plan (`tools/plan_multiple.R --time-needed`: windows + a per-setting stop-barrier allowance, against the plan's `max_wall_days`) and refuses to submit a plan that cannot fit; your own `--time` still wins. |

Validate the plan before committing an allocation to it —
`Rscript tools/plan_multiple.R --check` prints the sequence, the wall-clock arithmetic, and
refuses a plan whose holdout sits inside its own target domain. RUNBOOK_SLURM.md §6 "Several
domains in one job" is the walkthrough.

**Submit the diagnostic.**

| file | what it is |
|---|---|
| `diagnose_ceres.sh` | the `sbatch` script for `tools/diagnose_failures.R`. |
| `submit_diagnose.sh` | queues it. |

**The coupling worth stating:** `submit_diagnose.sh`, `submit_prepare.sh` and `submit_holdout.sh` all read
`ACCOUNT` out of `submit.local.sh`. So `submit.local.sh` is a prerequisite for every submission
here, not just the optimizer's — a fresh clone that has only ever run the diagnostic still has
to create it.

**The job names are deliberately distinct** — `t3opt`, `t3diag`, `t3prep`, `t3hold`, `t3multi` —
because each wrapper passes `--dependency=singleton`. That serialises repeat submissions of the
*same* kind (two diagnostics would contend for one node-local cache; two prewarms would fetch
the same keys twice and flush the durable tree against each other) without letting any of them
block a different kind.

The one pair that distinctness does **not** protect: `t3opt` and `t3multi` both want the same
node-local store, and because their names differ neither queues behind the other. Check with
`squeue -u "$USER"` before submitting one while the other is going.

**No container at all.**

| file | what it is |
|---|---|
| `setup_fallback_libs.R` | populates a personal R library from CRAN when the image is unavailable — 30–60 min of compiling `lme4`, `sommer`, `Matrix`. Run it from the optimizer root: `Rscript container/setup_fallback_libs.R`. |
| `FALLBACK_modules.md` | when to take that route, which modules to load, and how to verify it worked. |

The container is the better answer unless you need RStudio.
