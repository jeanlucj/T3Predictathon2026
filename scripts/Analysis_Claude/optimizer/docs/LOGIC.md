# Control logic: every mechanism, its trigger, and whether it fires

What `DESIGN.md` is to *structure*, this is to *control flow*. It answers one question for every
decision the optimizer makes: **under exactly what condition does this run, and has it ever run?**

It exists because of a specific failure. Four separate mechanisms had accumulated for one job —
building a population of randomly-drawn reference configurations — and **three of them had never
executed a single time**. Each was individually correct, individually documented, and individually
tested. The redundancy was invisible because each lived in its own section of its own document, in
prose. Nothing in the codebase or the docs put their trigger conditions next to each other.

So the format here is deliberate, and it is the point of the document:

| column | why it is here |
|---|---|
| **Trigger** | the actual predicate, transcribed from the code, not paraphrased |
| **Counts** | *the unit the predicate is denominated in* |
| **Order** | where it sits relative to the other mechanisms answering the same question |
| **Observed** | whether the store has ever recorded this branch running |

**`Counts` is the column that catches things.** The four-mechanism bug was a unit mismatch: a
budget denominated in "random draws" was spent against a condition denominated in "scored
configurations of any origin", and on a store holding several overlapping runs the second is
thousands when the first is zero. Read down the `Counts` column of a table and a mismatch is one
glance. Read the same mechanisms as prose and it is invisible.

**`Observed` is the column that proves things.** A design document records intent, so it cannot
by itself detect a predicate that is never true — ours asserted a 1-in-20 exploration rate that
was measured at 1-in-84. Only execution evidence settles it. §7 is that audit, and it is
reproducible in seconds.

> **Scope.** This is the *logic*. For why each rule is the rule, see `SEARCH_ALGORITHM.md`; for the
> quantitative-genetics content of the pipeline, see `dev/QUANTGEN_REVIEW.md`; for what broke
> historically, `LESSONS.md`.

---

## 1. The mechanism map

Eleven groups of mechanisms, by the question each answers. Detail follows in §2–§6.

| # | question | mechanisms | where | § |
|---|---|---|---|---|
| A | Which configuration is evaluated next? | 6 phases, in strict order | `optimizer.R::choose_config` | [2.1](#21-which-configuration-is-evaluated-next) |
| B | How is the reference population built? | 2 (was 4) | `optimizer.R::.reference_step` | [2.2](#22-how-is-the-reference-population-built) |
| C | What is owed replication? | 2 tiers, one rationed | `optimizer.R::.replication_backlog` | [2.3](#23-what-is-owed-replication) |
| D | Which configurations are in play? | 2 bar rules + deadband | `optimizer.R::.in_play` | [2.4](#24-which-configurations-are-in-play) |
| E | How is the surrogate fitted? | 3 modes, fall-through | `optimizer.R::choose_config` | [2.5](#25-how-is-the-surrogate-fitted) |
| F | Which `sd_config` shrinks the ranking? | 1 source, 2 routes, 1 gate | `optimizer.R::aggregate_scores` | [2.6](#26-which-sd_config-shrinks-the-ranking) |
| G | Is this task feasible at all? | 9 gates, sequential | `pipeline.R::run_pipeline` | [3](#3-feasibility-gates-domain-g) |
| H | Which method actually ran? | 7 silent degradations | `pipeline.R` throughout | [4](#4-silent-degradations-domain-h) |
| I | Does this evaluation count? | 4 scoring statuses | `evaluate.R::score_predictions` | [5.1](#51-does-this-evaluation-count-domain-i) |
| J | Is this row in this run's slice? | 3 filters, composed | `optimizer.R::choose_config` | [5.2](#52-is-this-row-in-this-runs-slice-domain-j) |
| K | When does a worker stop or skip? | 4 conditions | `run_optimizer.R`, `store.R` | [6](#6-worker-lifecycle-domain-k) |

**The two structural rules that make the whole thing legible**, both worth preserving:

1. **One decision, one implementation.** Where two call sites need the same judgement they call
   one function. `.best_panel_index` is the example — panel selection is needed both before and
   after merging, and the two drifted apart once (`pipeline.R:738–742`). Same for
   `.min_test`/`.min_train`, which gate feasibility and usability from a single definition so the
   two cannot leave a band of evaluations paid for and then discarded.
2. **Phases are mutually exclusive and ordered.** `choose_config` returns from the first phase
   that applies. Reading it as a priority list is correct; reading any phase in isolation is not.

---

## 2. The search loop

### 2.1 Which configuration is evaluated next?

`R/optimizer.R::choose_config` (`:908`). **Strictly ordered; the first match returns.**

| order | phase | trigger | counts | source tag | observed |
|---|---|---|---|---|---|
| 1 | Seeds | `any(seed_hashes ∉ done_hashes)` | distinct seed configs not yet evaluated **in this slice** | `seed:<name>` | **yes** (untagged era) |
| 2 | Reference-only | `isTRUE(settings$reference_only)` | — (mode flag; never exits) | `random_reference` | **yes** — 242 rows |
| 3 | Reference gate | `.reference_step(...)` non-NULL | tagged random draws **with a usable score** | `random_reference` | **yes** |
| 4 | Replication | `length(bl$base) > 0`, or `(nrow(evals)+w) %% every == 0` and `bl$extra` non-empty | evaluations per config | `replicate` | **yes** — 11,044 rows |
| 5 | Acquisition | surrogate fitted (`surro` non-NULL) | — | `acquisition_merf` / `_blocked` / `acquisition` | **merf only** |
| 6 | Random fallback | all three surrogate modes returned NULL | — | `random_fallback` | **never** |

**Worker offsetting.** Phases 1 and 4 both index into their candidate pool by
`((worker_index - 1) %% length(pool)) + 1`. This is load-spreading, not policy: selection sees
only what has *finished*, never what is in flight, and an evaluation runs far longer than the 20 s
launch stagger — so without the offset every worker picks the same answer. Six workers once spent
six evaluations on `Prediction1` before any other seed was touched.

**Phase 4's rationing is keyed on the store's row count**, not on a counter: `(nrow(evals) + w) %%
every`. One worker therefore alternates over time, and N workers split at any instant, without
any of them holding shared state.

### 2.2 How is the reference population built?

`R/optimizer.R::.reference_step` (`:860`). **This is the domain the four-mechanism defect was in.**
It is recorded here in both states, because the before-picture is the thing this document is for.

**Before (through build 0.9.0) — four mechanisms, one job:**

| mechanism | trigger | counts | ever fired |
|---|---|---|---|
| `n_random_init` | `n_scored < n_random_init` | **scored configs, any origin** | **never** — 0 rows, ever |
| `reference_every` | `step %% 20 == 0`, *after* Phase 2 | **steps reaching that phase** | 168 rows = 1 in 84, not 1 in 20 |
| Phase 1c gate | `drawn < reference_min_configs`, capped at `reference_max_configs` | **tagged draws** | yes, but never in a searching run |
| `reference_only` | mode flag | — | yes |

Three distinct units for one budget. `n_random_init` never fired because a slice is filtered by
*trial*, so it arrives carrying every configuration any overlapping run ever evaluated — 73% to
100% of each slice predated its own run's start. `n_scored` was past 25 on step one of every run.
`reference_every` was nearly inert because Phase 2's unrationed replication floor returns in front
of it and took 76% of all steps. And the gate counted configurations *drawn* while
`.reference_sd_config()` requires that many *usably scored* — at a ~9% infeasible rate it could
stop at 20 drawn with 18 usable, which is why the cap had a draw-past-the-floor loop that itself
never ran.

**Now — one mechanism:**

| mechanism | trigger | counts | notes |
|---|---|---|---|
| `n_random_reference_configs` | `usably_scored(tagged_draws) < n_random_reference_configs` | **tagged draws with a usable score** | `0` disables. Default 20 |
| `reference_only` | mode flag | same, but never exits | repairing one domain without searching |

The predicate is now denominated in the same unit the estimator consumes. `reference_only` is the
same step with the exit disabled, which is a *mode*, not a second mechanism.

**Membership rule.** `.reference_hashes()` reads `source` from each configuration's **first row in
the slice**. A recorded tag is required, and nothing else counts: rows written before tagging
began on 2026-11-03 belong to no reference population for any purpose. The arrival-order fallback
that used to stand in for them was removed — on a store of overlapping runs it named whichever
configurations arrived first, surrogate-chosen ones included, which is the original error one
level down.

### 2.3 What is owed replication?

`R/optimizer.R::.replication_backlog` (`:640`). Two tiers, and **only one is rationed**.

| tier | trigger | counts | rationed? |
|---|---|---|---|
| `base` | `n_eval < config_replication` | evaluations per config | **no** — served unconditionally, so the setting is a floor, not a suggestion |
| `extra` | `n_eval >= config_replication` **and** (config is a contender **or** (`n_eval < reference_replication` **and** config is in the reference population)) | evaluations per config | **yes** — one worker in `replicate_every` |

Both tiers count **evaluations, not distinct trials**, so the backlog always drains;
`choose_trial(cfg_hash =)` then spreads them over trials the config has not seen.

Two consequences of the unrationed floor worth holding onto:

- It is **why a persistent exploration rate cannot work** (§2.2): any mechanism placed after
  Phase 2 is behind a tier that takes 76% of steps.
- A config is excluded from the backlog entirely once `n_trial >= length(universe)` — it has run
  everywhere, so there is nothing left to spread onto.

`reference_replication` (4) only ever reaches the **rationed** tier, by construction: the
`n_eval < rr` clause sits inside `extra`. A large value therefore cannot starve the search.

### 2.4 Which configurations are in play?

`R/optimizer.R::.in_play` (`:716`), `.contenders` (`:736`). One claim, two possible bars, one
deadband.

| part | rule | formula |
|---|---|---|
| the claim | always | `ucb_i = mean_i + z·se_i` |
| the bar | `racing` (default) | `max_j(mean_j − z·se_j)` — the best *defensible* value about any config |
| the bar | `point` | `max_j(mean_j)` — optimistic against a point estimate |
| deadband | always | a config keeps its place if it misses the bar by `< resolution_delta` |

`z` does double duty under `racing` — it inflates the claim *and* lowers the bar — so the in-play
set grows about twice as fast in `z` as under `point`, and the two rules give comparable set sizes
at `z_racing ≈ z_point / 2`. At `z = 0` they are identical.

Two caps, deliberately different, which is a frequent source of confusion:

| consumer | cap | meaning |
|---|---|---|
| contender replication | top **8** by UCB | earns extra evaluations |
| parenthood (`get_parents`) | top `n_parents` = **32**, floored at `n_elites` | breeds |

So a configuration ranked 9th–32nd **breeds but is not deepened**. The cap exists because when
`sd_config` sits at the boundary the in-play set is *everything*, and unbounded parenthood is then
recombination among every configuration ever scored.

**A known scale defect, left in deliberately.** `mean_score` is on the correlation scale and `se`
on the z scale, so the claim and the bar mix the two; `tanh'(x)` runs 0.99 to 0.79 over the
occupied range, overstating `se` by up to a quarter at the top. Every `z` in
`dev/sweep_contender_z.R` is calibrated against this comparison, so fixing the scale without
re-sweeping would silently move the operating point (`LESSONS.md` #40).

### 2.5 How is the surrogate fitted?

`R/optimizer.R::choose_config` (`:1010–1028`). Three modes, **most structured first, each falling
through on failure.** All three fit on the **z scale**.

| order | mode | preconditions | rows | observed |
|---|---|---|---|---|
| 1 | `merf` | `surrogate_method == "merf"` **and** ≥ 2 distinct trials **and** ≥ `surrogate_min_obs` rows | one per (config, trial) | **yes** — 3,278 |
| 2 | `blocked` | mode 1 returned NULL, `surrogate_method ∈ {merf, blocked}`, ≥ 2 trials | one per (config, trial), `trial_id` a feature | **never** |
| 3 | `pooled` | modes 1–2 returned NULL | **one per config mean** | **never** |
| 4 | random fallback | all three NULL | — | **never** |

**The row-unit changes between modes**, which is the live unit-mismatch in this table: MERF and
blocked get one row per (config, trial); pooled gets one per *configuration*. So one
`surrogate_min_obs` threshold means different things in different modes, and a threshold far above
the configuration count leaves pooled unfittable. This is the coupling of `LESSONS.md` #39 — the
threshold used to *be* `n_random_init`, which silently guaranteed pooled could always fit.

A pre-filter runs before all three: **rows whose trial carries fewer than 2 distinct
configurations are dropped**, because an `rpart` split on a one-observation trial memorises noise.

### 2.6 Which `sd_config` shrinks the ranking?

`R/optimizer.R::aggregate_scores` (`:165`), `.blup_scores` (`:398`), `.reference_sd_config` (`:342`).
This is the deepest nesting of conditions in the system — a source, then a gate, then two routes,
then a fallback.

| step | trigger | outcome |
|---|---|---|
| **source** | `sd_config_source == "reference"` (default) | estimate on the reference population; else use the fit's own |
| **sufficiency** | reference population has `>= n_random_reference_configs` usably-scored configs | else decline → fit's own |
| **stability gate** | drop ⅓ of the reference configs at random, refit, ×25; **> 25% at the boundary** | decline → fit's own |
| **route A** | pin applied, fitted `sd_config > 0`, precision ratio `R <= 1000` | rescale lme4's own output by `R_i` |
| **route B** | pin applied, `R > 1000` (boundary fit) | recompute effects from trial-adjusted deviations |
| **fallback** | any of the above declines | fit's own REML `sd_config`; `estimator_note` records it |

Three things about this chain that matter for reading it:

- **The fallback is silent except for `estimator_note`.** A silent fallback also empties `se`, and
  `.contenders()` drops every config without one — so contender replication switches off entirely
  and the parent pool collapses to the `n_elites` floor. One declined estimate changes three
  downstream behaviours.
- **Route B's test cannot be `sd_config > 0`.** A REML fit at the boundary returns ~6e-17, which
  passes `> 0` while carrying no significant figures; every estimate then ties at the grand mean
  and the failure is silent. The test is on conditioning, not positivity.
- **The gate is a liveness guard on a prior.** The pinned value is treated as *known* — no
  allowance anywhere for its own uncertainty — so the resampling test is the only thing standing
  between a 20-configuration estimate and the entire ranking.

---

## 3. Feasibility gates (domain G)

`R/pipeline.R::run_pipeline` (`:25`). **Sequential; the first failure throws and the loop records
it.** Each is a quantitative-genetic floor as much as a control-flow branch — see
`dev/QUANTGEN_REVIEW.md` for whether the numbers are right.

| order | gate | trigger | counts | observed |
|---|---|---|---|---|
| 1 | `no_focal_obs` | focal trial returned no observations | rows | **never** |
| 2 | `too_few_train_trials` | `length(train_ids) < min_train_trials` (3) | **trials** | yes — 248 |
| 3 | `no_train_obs_after_mask` | CV masking left nothing | rows | yes — 9 |
| 4 | `too_few_train_acc` | `< 10` finite targets | **accessions** (hard-coded 10) | yes — 406 |
| 5 | `no_genotype_data` | projects found but no dosage matrix returned | matrices | yes — 1,284 |
| 6 | `too_few_markers` | `< 50` markers survive QC | **markers** | yes — 12 |
| 7 | `no_geno_overlap_in_panels` | `< 2` needed accessions in the kernel | accessions | **never** |
| 8 | `em_combine_failed` | `covariance_combiner` threw | — | **never** |
| 9 | `insufficient_geno_overlap` | `train_in < min_train_acc` (20) **or** `test_in < min_test_acc` (10) | **accessions** | yes — 9,606 |

**Four different units across nine gates** — trials, rows, accessions, markers. That is correct
here, because each gate guards a genuinely different resource. But note gate 4 counts accessions
against a hard-coded `10` while gate 9 counts them against `min_train_acc = 20`: the same quantity,
two thresholds, one of them not a setting.

**The `suspect` escalation.** Gates 5 and 9 can re-raise under `status = "suspect"` instead of
`infeasible`, when the funnel shows data that *should* be visible is not — projects found but zero
dosage, or both sides sizeable but barely intersecting (the signature of a name/synonym mismatch).
9 rows carry it. This is the one place the system distinguishes "this trial is hard" from "we may
have a bug", and it is worth keeping.

---

## 4. Silent degradations (domain H)

The pattern most likely to mislead a reader of the store: a configuration asks for method X, gets
method Y, and **the row is recorded under X's hash**. Each is individually defensible; together
they mean a config hash does not always identify a behaviour.

| # | asked for | falls back to | trigger | recorded? |
|---|---|---|---|---|
| 1 | `two_stage_blup` | weighted mean | lme4 missing **or** only 1 distinct study | **no** |
| 2 | `blue_lm` per trial | per-accession mean | `< 2` germplasm, or `lm()` threw | **no** |
| 3 | `.merge_markers` across panels | largest single panel | `< 50` shared markers | **no** |
| 4 | `em_combine` | single-panel GRM | only 1 panel survives QC | note, once per session |
| 5 | `gblup_sommer_GE` / `rkhs` | rrBLUP GBLUP backbone | sommer missing, `include_E == "no"`, or fit threw | **no** |
| 6 | `direct_blup` | `cond_expectation` | fit has no random effect for focal lines | note, once per session |
| 7 | `solve()` | `MASS::ginv()` | singular matrix | **no** |

Consequences, in increasing order of seriousness:

- **Diluted evidence.** #1 and #5 make distinct configurations behaviourally identical. Under #5,
  `gblup_rrblup`, `gblup_sommer_GE(include_E="no")` and `rkhs(include_E="no")` are **one
  configuration under three hashes**. The search cannot learn a difference that does not exist,
  and spends evaluations discovering that.
- **Mis-attributed results.** #3 changes the kernel from merged to single-panel and selects the
  replacement by *accession* count when the thing that failed was *marker* count.
- **A biased prior.** The reference population (§2.2) is a uniform draw over the configuration
  *space*, and `sd_config` is estimated on it. If a meaningful share of that space collapses to
  the same behaviour, the between-configuration variance is estimated across duplicates and biases
  low — which propagates into the pinned prior and therefore the whole ranking.

The two that *are* recorded (#4, #6) use `.note_geno_once()`, which emits to the session log once
per key — so they are visible to someone watching a run and invisible to someone reading the
store afterwards.

---

## 5. Scoring and scoping

### 5.1 Does this evaluation count? (domain I)

`R/evaluate.R::score_predictions` (`:110`). Ordered.

| order | status | trigger | observed |
|---|---|---|---|
| 1 | `non_finite` | rows joined but **none finite** | **never** |
| 2 | `too_few_overlap` | `n_finite < min_test` | **never** |
| 3 | `constant` | `sd(pred) == 0` or `sd(obs) == 0` | yes — 208 |
| 4 | `ok` | otherwise | yes — 68,546 |

Statuses 1 and 2 are **nearly, but not provably, unreachable**. Gate 9 (§3) requires
`test_in >= min_test_acc` before prediction and non-finite targets are dropped at
`pipeline.R:48`, which covers the ordinary paths. But `score_predictions` counts the *join* of
predictions with observations, and `test_in` is `focal_acc ∩ geno_acc` while `obs` covers only
focal accessions that actually carry a yield observation — so a trial whose accession list
includes genotyped lines with no phenotype could in principle join fewer than `min_test`. It has
not happened in 80,360 rows. Read these as assertions that also have a live, if narrow, path.

Status 3 is live, and it is the interesting one: a constant prediction is recorded as **NA
(unmeasured)** rather than as **0 (no predictive ability)**. So a configuration that reliably
degenerates accumulates NA rows, counts toward `n` but not `n_ok`, and is never penalised in the
ranking. 208 rows. (`QUANTGEN_REVIEW.md` Q6.)

### 5.2 Is this row in this run's slice? (domain J)

`choose_config` composes exactly three filters, in this order, and **everything downstream
inherits the result** — seeds, the done/avoid set, aggregation, the surrogate, the incumbent:

| filter | predicate | note |
|---|---|---|
| `filter_evals_to_universe` | `trial_id ∈ run's pinned trial ids` | **ids, never metadata** — a T3 rename cannot move a stored row in or out |
| `filter_evals_to_scheme` | `scheme == optimize_scheme` | CV0 and CV00 are never pooled |
| `filter_evals_to_build` | `build == settings$build` | |

**The universe filter keeps a row if its *trial* is in the list, whoever produced it.** That single
fact is the root cause of the §2.2 defect: it is what makes a slice arrive pre-populated, and it is
correct — the whole point is that evidence accumulates on a target across runs. Any predicate about
"has this run explored enough" must therefore be denominated in something this filter does not
inherit. Tagged draws are such a thing; scored configurations are not.

Pinning to **ids** rather than to a metadata query is the fix for the August 2026 livelock, where a
mid-run trial rename made the universe shift underneath a running optimization (`LESSONS.md`,
`project_optimizer_replicate_livelock`).

---

## 6. Worker lifecycle (domain K)

| mechanism | trigger | effect | where |
|---|---|---|---|
| claim | `INSERT OR IGNORE` into `claims` on (config, trial, scheme) | unique index admits one row; the inserter wins | `store.R:598` |
| stale claim | **owner pid is gone** — never elapsed time | reaped to `claims_reaped`, pair freed | `store.R:566` |
| skip | pair already done or claimed | iteration stores nothing | `run_optimizer.R` |
| halt | `consec_skipped >= max_consec_skip` (50) | worker exits | `run_optimizer.R:234` |

Two deliberate choices here. **A claim is stale only when its owner is dead**, not when it is old —
a claim held for three days by a live process is valid, and timing out would duplicate work.
And **dead claims are copied before deletion**, because a reaped claim is the only record that a
worker was killed; without `claims_reaped` a worker that died would vanish from the diagnostics
within seconds.

`max_consec_skip` is the livelock guard: before it existed, a run whose universe no longer matched
its pinned trials would skip forever, storing nothing, looking alive.

---

## 7. Liveness audit — branches never observed

Run against `state/evals_backup20261226.sqlite`: 80,360 rows, 2026-09-04 to 2026-12-24.

**Nine branches have never executed.** Each is one of: correctly rare, a defensive assertion, or a
defect — and which one is exactly the question to ask.

| branch | domain | reading |
|---|---|---|
| `n_random_init` | B | **defect, now removed** — wrong unit; 0 rows in its entire lifetime |
| `random_fallback` | A | correctly rare — needs all three surrogate modes to fail |
| `acquisition_blocked` | E | never needed; MERF has always fitted |
| `pooled` surrogate | E | never needed; but see the `surrogate_min_obs` unit mismatch in §2.5 |
| `no_focal_obs` | G | assertion — the catalogue only lists trials with observations |
| `no_geno_overlap_in_panels` | G | **worth checking**: raised at 4 sites in `build_kernel`, yet the *later* gate 9 fired 9,606 times. Likely subsumed |
| `em_combine_failed` | G | either `em_combine` is robust, or the panels never reach it |
| `non_finite` | I | assertion — non-finite targets dropped upstream |
| `too_few_overlap` | I | assertion — gate 9 enforces the same floor earlier |

Also visible in the same audit, and not a liveness question:

- **65,796 rows are untagged** (82%) — written before `source` existed, 4 Sep to 6 Nov. No
  phase-level analysis can reach them, which is why §2.2's membership rule requires a tag.
- **41 `error` rows carry raw exception text**, not a classified code: `$ operator is invalid for
  atomic vectors` from BrAPI (the `LESSONS.md` #7 class) and an lme4 grouping-factor error. These
  are unhandled conditions reaching the generic handler. Worth classifying.

### Reproducing it

Both halves are one-liners, which is the point — this should be re-run after any change to the
phase logic, not re-reasoned about.

```bash
# branches the code can emit
grep -rhoE 'infeasible\("[a-z_]+"' R/*.R | sed 's/infeasible("//;s/"//' | sort -u
grep -rhoE 'source = "[a-z_]+"' R/optimizer.R | sort -u

# branches the store has ever seen
sqlite3 state/evals.sqlite "SELECT status, COUNT(*) FROM evals GROUP BY status;"
sqlite3 state/evals.sqlite "SELECT reason, COUNT(*) FROM evals WHERE status!='ok' GROUP BY reason ORDER BY 2 DESC;"
sqlite3 state/evals.sqlite "SELECT COALESCE(NULLIF(source,''),'(untagged)'), COUNT(*) FROM evals GROUP BY 1 ORDER BY 2 DESC;"
```

Diff the two lists. Anything in the first and not the second is a branch to account for.

---

## 8. How to keep this true

Three habits, in order of how much they would have helped:

1. **State a conditional budget in the unit it is spent in.** If the budget is "random draws", the
   condition must count random draws. This one rule would have prevented the §2.2 defect outright,
   and it is the thing the `Counts` column exists to make checkable.
2. **When you fix a predicate, delete the thing it replaced.** Four mechanisms for one job meant
   the live one could not be read off the code. Three of the four had never spent an evaluation.
3. **Re-run §7 after touching phase logic.** A document records intent; the store records
   behaviour. Only the second can tell you a branch is dead.

And one thing not to do: do not resolve an apparent redundancy by adding a flag to choose between
the mechanisms. That was the state between 6 Nov and 27 Dec, and it is why a gate, a rate, a
one-time budget and a mode all coexisted.
