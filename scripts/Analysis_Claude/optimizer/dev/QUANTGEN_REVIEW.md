# Quantitative-genetics decision inventory

Every statistical and quantitative-genetic decision the optimizer makes, stated in quant-gen
terms with a `file:line` so it can be checked against the code. Written to be reviewed in
sittings rather than at one go.

**This is a worksheet, not documentation.** Record verdicts in it. It is tracked by git, so the
notes are durable and diffable.

## How to use it

Decisions are grouped into **nine chunks**, each sized to roughly 30–60 minutes. They are
ordered so that an error found early changes what the later ones mean — chunk 1 and chunk 2 are
the ones where a wrong answer invalidates the most downstream work, so they come first even
though they are not where the interesting modelling is.

Each decision carries:

- **What** — the choice, in quant-gen language.
- **Where** — `file:line`, the code that implements it.
- **Alternative** — what else it could have been; what the submissions did, where that differs.
- **Why it matters** — the consequence of getting it wrong, and how it would show up.
- **Verdict** — yours to fill in.

Mark each verdict line with one of:

| mark | meaning |
|---|---|
| `OK` | sound as implemented |
| `OK?` | probably fine, but record the reservation |
| `CHANGE` | wrong, and should be changed — say to what |
| `ASK` | needs a conversation before a verdict |
| `—` | not yet reviewed (the starting state) |

I have deliberately **not** pre-judged these. Where I have an opinion it is in *Why it matters*
and labelled as such; the point of the exercise is your reading, not mine.

## What I found while writing it

A few things are not judgement calls, though, and they are collected here rather than left to be
discovered in chunk 7.

**Not judgement calls.** These look like defects:

- **Q48 — subtask B is bypassed on the sommer path.** `.fit_sommer_GE` rebuilds its own input
  from raw `train_obs` with a plain group-mean, so outlier removal, standardization, BLUE
  estimation and G×E weighting are all skipped whenever that branch is taken. Subtask B becomes
  inert while the store still records its parameters as part of the configuration. The one I
  would look at first.
- **Q47 — `gblup_sommer_GE` is G + E, not G×E.** Main effects for genotype and environment, no
  interaction term. **Nothing in this pipeline models crossover G×E**, despite the method name and
  the `ge_weighting` knob in subtask B both suggesting otherwise.
- **Q50 — `predict_post.min_overlap` is dead code.** Its range tops out at 15 while
  `run_pipeline` has already declined the task below `min_train_acc = 20`, so the branch cannot be
  entered. If it did run it returns a constant vector, which `score_predictions` then rejects.
- **Q22, Q42, Q43, Q65 — one behaviour wearing several config hashes.** Four places where
  distinct configurations are behaviourally identical (silent degradation to a simpler method,
  parameters sampled but ignored, three model methods collapsing to one code path). This dilutes
  the evidence the search accumulates and, via Q65, may bias the `sd_config` prior downward.
- **Q6 — a constant prediction is recorded as unmeasured, not as useless.** Status `constant`
  yields NA rather than a score of 0, so a configuration that always degenerates is never
  penalized in the ranking.

**Where to spend your time.** Ranked, for the decisions that *are* judgement calls:

1. **Q38** — EM degrees of freedom from Galwey's effective-n, re-centred on an arbitrary 60 with
   the spread capped at 15. The most substantive modelling decision in the pipeline.
2. **Q56** — `sd_config` pinned from the reference population and treated as known. A chain of
   three non-obvious statistical decisions.
3. **Q10** — QC and VanRaden allele frequencies estimated on the full panel population, which
   includes the focal lines. Not phenotypic leakage, but it is a transductive choice.
4. **Q15** — a Gaussian on unscaled lat/long and 0.1·Δyear standing in for environmental
   similarity, where two submissions used actual weather.
5. **Q46** — leave-one-accession-out tunes λ for predicting a new line in the same trials, while
   the task is predicting a new trial.

**The number that has to move.** Q66: the holdout test currently shows **no detected advantage**
for the optimized arm over the seeds — pooled −0.0120 z, SE 0.0220, one-sided p 0.71, as of
26 December 2026. Whatever this review concludes about the decisions below, that is the headline,
and the standard error is wide enough that an effect of the size `sd_config` implies would not be
resolved by the current holdout design.

## Progress

| chunk | topic | decisions | status |
|---|---|---|---|
| 1 | [What is being predicted, and scored](#chunk-1--what-is-being-predicted-and-scored) | Q1–Q6 | not started |
| 2 | [Cross-validation and leakage](#chunk-2--cross-validation-and-leakage) | Q7–Q11 | not started |
| 3 | [Training-set construction](#chunk-3--training-set-construction-subtask-a) | Q12–Q17 | not started |
| 4 | [Phenotype preprocessing](#chunk-4--phenotype-preprocessing-subtask-b) | Q18–Q25 | not started |
| 5 | [Marker QC and panel choice](#chunk-5--marker-qc-and-panel-choice-subtask-c) | Q26–Q33 | not started |
| 6 | [Relationship matrices](#chunk-6--relationship-matrices-subtask-d) | Q34–Q42 | not started |
| 7 | [Model fitting and prediction](#chunk-7--model-fitting-and-prediction-subtasks-e-f) | Q43–Q51 | not started |
| 8 | [Score aggregation](#chunk-8--score-aggregation-across-trials) | Q52–Q59 | not started |
| 9 | [What the search optimizes](#chunk-9--what-the-search-actually-optimizes) | Q60–Q66 | not started |

Update the status column as you go (`not started` → `in progress` → `done`).

---

# Chunk 1 — What is being predicted, and scored

The definitional layer. If the response variable or the scoring rule is wrong, every
configuration is being ranked on the wrong quantity and nothing downstream can rescue it.

### Q1. The response variable is a within-trial BLUE, not a raw plot value

**What.** For the focal (test) trial, the observed truth is a per-accession BLUE from
`value ~ 0 + germplasm_name (+ rep + block)`, fitted by OLS within that trial alone.
`rep` and `block` enter only when they have more than one level.

**Where.** `R/pipeline.R:382` (`.per_acc_blue`), `R/pipeline.R:358` (`.blue_per_trial`).

**Alternative.** A spatial model (AR1×AR1, SpATS, row–column), or incomplete-block as random
rather than fixed. All five submissions also used a fixed-effect per-trial BLUE, so this matches
the field — but the field here is five entries, not a literature consensus.

**Why it matters.** Any spatial trend left in the focal BLUEs is noise in the target, which
depresses every configuration's correlation roughly equally — so it mostly costs *power to
discriminate configurations*, rather than biasing the ranking. It biases the ranking only if a
configuration's merit interacts with spatial noise. My read is that this is a defensible
simplification, but it is the single largest unmodelled term in the target.

**Verdict.** `—`

> notes:
>
>

### Q2. The BLUE has no intercept, so coefficients are accession means

**What.** `value ~ 0 + germplasm_name + ...` — the no-intercept form, so each germplasm
coefficient is that accession's estimated mean rather than a contrast with a reference level.
When `rep`/`block` are present they are *also* fitted without their own reference level being
absorbed into an intercept.

**Where.** `R/pipeline.R:369`.

**Alternative.** With an intercept, then add it back to the contrasts.

**Why it matters.** With `0 +` and a second factor in the model, R puts the first factor on full
dummy coding and the second on contrast coding. The germplasm coefficients are then means
*at the reference level of rep/block*, not marginal means. For a balanced trial that is a
constant shift and correlation is unaffected; for an unbalanced one it is a per-accession
distortion. Worth checking whether it matters at the imbalance levels actually present.

**Verdict.** `—`

> notes:
>
>

### Q3. Scoring is Pearson correlation of predicted vs observed BLUEs

**What.** The score for one (config, trial, scheme) is `cor(pred, obs)` over the accessions that
join — Pearson, untransformed, unweighted.

**Where.** `R/evaluate.R:133`.

**Alternative.** Spearman (rank), or a regression-based measure (slope, or predictive ability
divided by `sqrt(h²)` to give accuracy rather than predictive ability). The Predictathon itself
scores on correlation, which is the strongest argument for this choice.

**Why it matters.** Pearson is sensitive to a handful of extreme BLUEs, and does not penalize
bias or miscalibrated slope at all — a configuration that predicts the right ranking on the
wrong scale scores identically to one that is calibrated. Since the optimizer's whole purpose is
to pick a pipeline for deployment, whether calibration should count is a real question.

**Verdict.** `—`

> notes:
>
>

### Q4. Predictive ability, not accuracy — no h² divisor

**What.** Nothing divides the correlation by `sqrt(h²)`. Trials differ in heritability, and a
configuration evaluated on a low-h² trial is scored on a lower ceiling.

**Where.** `R/evaluate.R:133`; contrast `R/evaluate.R:202` where the *simulated* world multiplies
by heritability explicitly.

**Alternative.** Estimate per-trial repeatability from the replicate structure and divide.

**Why it matters.** The trial random effect in the aggregation step (Q53) absorbs a constant
per-trial offset, which handles the *mean* effect of trial heritability. It does not handle the
*interaction*: if configurations differ in how well they exploit a high-h² trial, the
trial-effect correction will not remove it. Whether this matters depends on whether
configuration merit and trial heritability interact — testable, and not currently tested.

**Verdict.** `—`

> notes:
>
>

### Q5. A score needs ≥ 10 test accessions, and so does a usable score

**What.** `min_test_acc = 10`. Below it `score_predictions()` returns NA with status
`too_few_overlap`, and `aggregate_scores()` independently refuses to *use* a score below it.

**Where.** `R/evaluate.R:125`, `R/optimizer.R:.fisher_weights` (`.usable`), `settings.R:237`.

**Alternative.** A higher floor (20, 30), or none with the weighting left to do the work.

**Why it matters.** `SE(r) ≈ 1/sqrt(n-3)`, so at n = 10 the standard error of a single
correlation is ~0.38 — far larger than the between-configuration SD the search is trying to
resolve (`sd_config` is estimated at 0.015–0.075 depending on slice). Ten test lines is a very
noisy datum. It is admitted because excluding it loses whole trials, and the weighting is
supposed to discount it; whether that trade is right is a judgement call on your side.

**Verdict.** `—`

> notes:
>
>

### Q6. Zero variance in predictions scores as a failure, not as zero

**What.** If `sd(pred) == 0` or `sd(obs) == 0` the evaluation returns NA with status
`constant`, rather than scoring 0.

**Where.** `R/evaluate.R:129`.

**Alternative.** Score it 0 — a pipeline that predicts a constant has genuinely no predictive
ability, and recording that as "no information" rather than "no ability" lets the search keep
proposing it.

**Why it matters.** This is the difference between "we could not measure this configuration" and
"we measured it and it is useless". The current choice means a configuration that always
degenerates to a constant accumulates NA rows, counts toward `n` but not `n_ok`, and is never
penalized in the ranking. My read: this is the most likely candidate in chunk 1 for an actual
change, but it depends on whether a constant prediction is a *pipeline* failure (correctly
infeasible) or a *modelling* outcome (should score 0). The `predict_post` fallback at
`R/pipeline.R:961` returns `mean(targets)` for every test line, which is exactly a constant —
so this path is reachable by a legitimate configuration, not only by a bug.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 2 — Cross-validation and leakage

What CV0 and CV00 mean here, and whether the masking is airtight. A leak invalidates the
comparison between configurations that exploit it and those that do not.

### Q7. CV00 masks by accession NAME across all training trials

**What.** CV0 keeps every training observation. CV00 drops every training observation whose
`germplasm_name` appears in the focal trial's accession list.

**Where.** `R/pipeline.R:105` (`mask_cv`).

**Alternative.** Masking by genotype identity rather than name (two names, one line); masking
only within the focal trial's own program.

**Why it matters.** This is the Jarquin et al. (2017) CV00 definition and matches the
Predictathon spec. The exposure is synonymy: if the same line appears in a training trial under
an old preliminary name, CV00 does not mask it, and the configuration gets a free observation on
a "held-out" line. We know T3 synonymy is real and material — `project_vcf_synonym_matching`
exists because archived VCF samples use synonym names. Whether the *phenotype* side has the same
exposure is, as far as I can tell, unverified.

**Verdict.** `—`

> notes:
>
>

### Q8. Masking happens before target construction, not after

**What.** `mask_cv()` runs on the raw observations, then `build_targets()` computes BLUEs and the
cross-trial aggregate from what survives.

**Where.** `R/pipeline.R:42–44`.

**Alternative.** Compute BLUEs on everything, then drop masked accessions.

**Why it matters.** This ordering is correct and worth confirming as such: computing the
per-trial BLUE first would let a focal accession influence the trial mean, the rep/block
estimates, and hence every *other* accession's BLUE in that trial — a subtle leak that survives
dropping the accession afterwards. The current order forecloses it.

**Verdict.** `—`

> notes:
>
>

### Q9. The focal trial is removed from its own training set by id

**What.** `train_ids <- setdiff(train_ids, focal_id)`.

**Where.** `R/pipeline.R:36`.

**Alternative.** None needed — but note it is by study id, so a focal trial duplicated in T3
under two study ids would not be caught.

**Why it matters.** Low exposure, but the consequence is total (the trial predicting itself).
Whether T3 holds duplicate studies for any of the 9 focal trials is checkable.

**Verdict.** `—`

> notes:
>
>

### Q10. Genotype QC and allele frequencies are estimated on the full panel population, including focal lines

**What.** Marker QC (MAF, missingness) and the VanRaden allele frequencies `p` are computed on
each panel's *whole* genotyped population — which includes the focal trial's accessions — and the
GRM is subset afterwards.

**Where.** `R/pipeline.R:443` (`choose_geno_sources` loads full populations), `R/pipeline.R:833`
(`.qc_markers`), `R/pipeline.R:799` (`p <- colMeans(X)/2`).

**Alternative.** Estimate `p` and QC on the training lines only, then project the focal lines
onto that basis.

**Why it matters.** This is the decision I would most like your verdict on, because it is both
deliberate and arguable. It is *not* phenotypic leakage — no focal phenotype is used — and
estimating `p` on the full population is the standard VanRaden practice and is what makes the
GRM a consistent estimate of relatedness. But it does mean the centring basis has seen the test
lines, which under a strict transductive/inductive distinction some would call information
leakage. The practical argument for it is strong (`p` from 20 training lines is badly estimated,
and LESSONS #12 records that doing it the other way broke the GRM). The argument against is
purely about what "held out" means.

**Verdict.** `—`

> notes:
>
>

### Q11. CV0 may blend the observed focal BLUE back into the prediction

**What.** Under CV0 with `blend_obs_w > 0`, test accessions that also appear in the training
targets get `w * observed_training_target + (1-w) * prediction`. Weight is searchable on
`[0, 0.95]`.

**Where.** `R/pipeline.R:994–1000`; search range `R/config_space.R:103`.

**Alternative.** Not offering the blend at all.

**Why it matters.** Under CV0 this is legitimate — those accessions' phenotypes in *other* trials
are genuinely available information, and using them is what a deployed pipeline would do. It is
guarded to CV0 (under CV00 the phenotypes were masked, so the blend finds nothing). The question
is whether it is *scientifically interesting*: a high blend weight under CV0 is partly measuring
"how often do focal lines recur in training", a property of the trial, not of the pipeline. The
simulated objective encodes exactly this intuition (`R/evaluate.R:193`: helps under CV0, hurts
under CV00), which means the sim test would not catch it if the real effect were pathological.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 3 — Training-set construction (subtask A)

Which historical trials contribute phenotypes. This is where the submissions differed most.

### Q12. Relatedness between trials is counted in germplasm-name space, not genomically

**What.** `accession_overlap` and the `genomic` similarity measure both count *shared accession
names* between trials. No marker information enters.

**Where.** `R/pipeline.R:190` (`.germ_overlap`), `R/pipeline.R:273`.

**Alternative.** Mean genomic relationship between the two trials' panels (what Prediction3 did
with its trial-level genomic similarity matrices).

**Why it matters.** Name overlap is a crude proxy for genomic relatedness: two trials with zero
shared lines but drawn from the same breeding pool are genomically close and will be scored as
unrelated. This is the single biggest gap between the search space and what Prediction3 actually
submitted — `seeds.R:37` acknowledges it. It biases training-set selection toward trials that
literally re-tested the same cultivars.

**Verdict.** `—`

> notes:
>
>

### Q13. Candidate trials are restricted to those measuring the focal trait

**What.** Only trials in the focal-trait catalogue (grain yield, `observationVariableDbId`
84527) are candidate training trials.

**Where.** `R/pipeline.R:200`, `settings.R:185–187`.

**Alternative.** Allow correlated traits as secondary information (multi-trait GBLUP).

**Why it matters.** Correct as a single-trait design. I checked the known trap here — the one
recorded in `reference_t3_trait_trial_filter`, that filtering T3 trials by the `name|CO_id` string
silently returns *all* trials — and it is **not** present: `trial_catalog()` filters on
`focal_trait_db_id` (`R/data_access.R:335`), while the `focal_trait` name string is used only by
`get_observations()` to pick the right trait's rows *within* a trial (`R/data_access.R:596`). The
two settings have distinct jobs and the trial filter uses the id. Nothing to check here unless you
want multi-trait.

**Verdict.** `—`

> notes:
>
>

### Q14. The secondary tier pools germplasm across all primary trials

**What.** With `primary_only = "no"`, the secondary tier pools the germplasm of *all* primary
trials into one set and finds trials sharing ≥ `secondary_min` accessions with that pool.

**Where.** `R/pipeline.R:125–129`.

**Alternative.** A separate hop from each primary trial, intersected or unioned.

**Why it matters.** Judging a candidate against the pooled set means a trial sharing 3 lines with
each of 5 primary trials qualifies at `secondary_min = 12`, while a trial sharing 11 with one
primary trial does not. Whether that is the right notion of "friend of a friend" is a modelling
choice. As the pool grows the threshold becomes easier to clear, so the effective stringency
depends on how many primary trials there were.

**Verdict.** `—`

> notes:
>
>

### Q15. Environmental similarity is a Gaussian on lat/long/year

**What.** `exp(-d²/10)` where `d² = Δlat² + Δlong² + (0.1·Δyear)²`. Degrees of latitude and
longitude are added unscaled; year is down-weighted by 0.1 before squaring.

**Where.** `R/pipeline.R:284–290`.

**Alternative.** Actual weather covariates (Prediction4 and Prediction5 both fetched NASA POWER /
historical weather and computed environmental similarity from it); or at minimum scaling
longitude by `cos(latitude)` so a degree means the same distance in both directions.

**Why it matters.** At 40°N a degree of longitude is ~0.77 of a degree of latitude, so east–west
distance is over-weighted by ~30%. The bandwidth (`/10`) is fixed, not searchable, so the kernel
has a hard scale: at `d² = 10` similarity is `1/e`, i.e. ~3 degrees. And `0.1·Δyear` makes 10
years equivalent to 1 degree of latitude, which is an assertion about how fast environments
change in time relative to space. All three constants are undefended in the code. This is the
clearest instance in the inventory of geography standing in for environment.

**Verdict.** `—`

> notes:
>
>

### Q16. Unknown coordinates or year make a trial maximally dissimilar, not unknown

**What.** A candidate with `NA` latitude, longitude or year gets similarity 0, not NA.

**Where.** `R/pipeline.R:287–290`.

**Alternative.** Impute, or exclude such trials from similarity-based selection entirely.

**Why it matters.** The code comment says a quarter of the T3 catalogue has `year = NA`, so this
is not a corner case — it systematically excludes a quarter of the catalogue from
`top_k_similar(environmental)` and down-weights it in `ge_weighting`. The engineering reason (an
NA weight poisons `weighted.mean`) is sound; the statistical consequence is that
"unknown" and "far away" are being conflated for a large fraction of the data.

**Verdict.** `—`

> notes:
>
>

### Q17. `same_program` truncates by head() when over the cap

**What.** If a program has more than `prog_cap` trials, it is filtered to those sharing the
focal location *or* year, then truncated with `head()` — i.e. by whatever order the catalogue
came back in.

**Where.** `R/pipeline.R:141–145`.

**Alternative.** Rank by similarity (or recency) before truncating.

**Why it matters.** Arbitrary truncation makes the training set depend on catalogue row order,
which is not a property of the data. Prediction5 did essentially this filtering (same program,
then location/year if > 20 trials), so the *filter* is faithful to a submission; the `head()` is
the part that has no scientific content. Low stakes if the filter usually brings it under the cap.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 4 — Phenotype preprocessing (subtask B)

Turning many trials' plot data into one target value per accession. Four methods, plus
standardization, outlier removal and G×E weighting as orthogonal knobs.

### Q18. Outlier removal is per-trial |z| > threshold on raw plot values

**What.** Within each training trial, drop observations more than `z_thr` SDs from that trial's
mean. `z_thr` is searchable on `[2, 5]`; applies to `blue_lm` and `trial_center` only.

**Where.** `R/pipeline.R:304–311`.

**Alternative.** Residual-based outlier detection (after fitting germplasm/rep/block), which is
the standard practice — an extreme plot from a genuinely high-yielding line is not an outlier.

**Why it matters.** Removing on the *raw* value means the top and bottom tails of the genetic
distribution are preferentially removed, which truncates genetic variance and attenuates the
correlation. At `z_thr = 2` this is aggressive. Prediction1 used |z| > 3 on raw values too, so
the seed is faithful — but the search can push it to 2.

**Verdict.** `—`

> notes:
>
>

### Q19. Per-trial z-standardization is offered as a separate knob

**What.** `standardize = "per_trial_z"` rescales each trial's values to mean 0, SD 1 before the
per-trial BLUE step.

**Where.** `R/pipeline.R:312–317`.

**Alternative.** Leave on the kg/ha scale and let the trial random effect handle location
differences.

**Why it matters.** Standardizing by trial SD assumes between-trial SD differences are nuisance
scale, not genetic signal. If one trial genuinely expressed more genetic variance (better
heritability), dividing it by its own SD throws that away and weights it equally with a noisy
trial. Conversely, *not* standardizing lets a high-variance trial dominate the cross-trial mean.
Both defensible; it is searchable, so the optimizer will pick — the question is whether the
objective can tell the difference.

**Verdict.** `—`

> notes:
>
>

### Q20. Interaction between standardization and outlier removal

**What.** Outlier removal runs *before* standardization, both inside `build_targets`.

**Where.** `R/pipeline.R:304` then `:312`.

**Alternative.** Reverse, or compute z on robust statistics (median/MAD).

**Why it matters.** The SD used for the z-threshold is computed on the un-standardized data and
is itself inflated by the outliers it is trying to find — the classic masking problem. With one
very extreme plot, the SD grows enough that the plot falls inside `z_thr` and survives. A
median/MAD threshold would not have this property. Worth a verdict on whether it matters at the
outlier rates actually present in T3 yield data.

**Verdict.** `—`

> notes:
>
>

### Q21. `two_stage_blup` shrinks accessions across trials with a fixed trial effect

**What.** `lmer(value ~ (1|germplasm_name) + study_id)` on the per-trial BLUEs, then the target
is `ranef + mean(per_trial$value)`.

**Where.** `R/pipeline.R:339–346`.

**Alternative.** Weight the stage-2 input by stage-1 precision (the standard two-stage
correction), or fit the trial effect as random.

**Why it matters.** Two issues worth your eye. First, the stage-1 BLUEs enter stage 2 **unweighted**
— a BLUE from a 2-rep trial counts the same as one from a 4-rep trial, which is the known
deficiency of naive two-stage analysis. Second, adding back `mean(per_trial$value)` rather than
the model intercept `fixef(fit)[1]` shifts every target by (grand mean − intercept); harmless for
correlation but means the targets are not on the scale the model fitted.

**Verdict.** `—`

> notes:
>
>

### Q22. `two_stage_blup` silently degrades to a weighted mean

**What.** The BLUP branch requires lme4 *and* more than one distinct study. Otherwise it falls
through to the default `(weighted) mean per accession`. No record is kept that it did.

**Where.** `R/pipeline.R:339` (the guard), `:348–354` (the fallthrough).

**Alternative.** Record the degradation, as `predict_post` does at `R/pipeline.R:984`.

**Why it matters.** `two_stage_blup` and `raw_mean` become the same configuration in the
single-trial case, and the store records them under different config hashes. The search then
sees two configurations with identical behaviour and cannot learn the difference. Minor for
ranking, but it dilutes the evidence for a block the search is trying to evaluate.

**Verdict.** `—`

> notes:
>
>

### Q23. `trial_center` re-adds the global mean, mixing scales

**What.** `value - mean(value_within_trial) + mean(train_obs$value)` — centre each trial, then
shift everything by the grand mean of the *pre-outlier-removal* observations.

**Where.** `R/pipeline.R:323–327`.

**Alternative.** Centre and leave centred; or use the post-filter grand mean.

**Why it matters.** `train_obs` is the unfiltered frame (`obs` is the filtered one), so the
constant added back is computed on data that outlier removal has already rejected. Correlation is
invariant to a constant shift, so this is cosmetic *unless* it feeds `ge_weighting`'s
`weighted.mean` — which it does. Low stakes, but it is an inconsistency.

**Verdict.** `—`

> notes:
>
>

### Q24. G×E weighting is an exponentiated environmental similarity

**What.** With `ge_weighting = "env_gaussian"`, trial weights are
`exp(log(max(sim, 1e-6)) / ge_bandwidth)` — i.e. `sim^(1/bandwidth)` — and the cross-trial
aggregate becomes a weighted mean. Bandwidth searchable on `[0.3, 3]` log-uniform.

**Where.** `R/pipeline.R:334–337`, `:350–353`.

**Alternative.** Fit G×E explicitly (a reaction-norm or multi-environment model) rather than
weighting the phenotypes — which is what Prediction4 did and what `gblup_sommer_GE` offers in
subtask E.

**Why it matters.** This is phenotype weighting standing in for a G×E model: it says "trials in
similar environments tell us more about this environment", which is reasonable, but it cannot
represent crossover interaction (a line that is good *here* and bad *there*). The floor at
`1e-6` means a dissimilar trial gets weight `1e-6^(1/bandwidth)` — at bandwidth 3 that is 0.01,
at bandwidth 0.3 it is effectively 0, so the bandwidth range spans "mild tilt" to "hard
selection". Note the weight inherits every concern from Q15 and Q16, since `sim` is that
Gaussian.

**Verdict.** `—`

> notes:
>
>

### Q25. Non-finite targets are dropped, and 10 finite targets are enough to proceed

**What.** Targets that are not finite are removed, and the pipeline proceeds if ≥ 10 remain
(hard-coded), before the later `min_train_acc = 20` genotyped-overlap check.

**Where.** `R/pipeline.R:48–53`.

**Alternative.** Tie the floor to `min_train_acc`.

**Why it matters.** The 10 here is a different number from `min_train_acc = 20` at
`R/pipeline.R:76`, so a trial can pass the phenotype gate and fail the genotype gate — which is
fine and is what the funnel diagnostics are for. Worth confirming 10 is deliberate rather than
left over. A GBLUP on 10–20 training lines is not going to generalize regardless.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 5 — Marker QC and panel choice (subtask C)

Which genotyping projects to use and how markers are filtered. Mostly engineering, but three
decisions here have direct statistical consequences.

### Q26. Dosages are assumed {0,1,2} and the assumption is enforced

**What.** `.vanraden()` checks that the dosage minimum is not negative and halts with
`bug_dosage_coding` if it is, because `p = colMeans(X)/2` is only an allele frequency under
{0,1,2} coding.

**Where.** `R/pipeline.R:792–798`.

**Alternative.** Accept {-1,0,1} and detect the coding.

**Why it matters.** This guard exists because of two prior incidents (`LESSONS #11`, and the
`project_prediction3_dosage_bug` transposition). Confirm the guard is sufficient: it catches a
negative minimum, but a matrix that is all-{0,1} (a monomorphic-ref panel, or a 0/1 presence
coding) would pass and yield `p` half its true value.

**Verdict.** `—`

> notes:
>
>

### Q27. QC thresholds are searchable, and QC is per-configuration

**What.** `maf ∈ [0.01, 0.10]`, `max_missing ∈ [0.10, 0.50]`, both continuous and searchable.
Markers are filtered per configuration, so the marker set differs between configurations.

**Where.** `R/config_space.R:74–75`, `R/pipeline.R:839`.

**Alternative.** Fix them at conventional values (0.05, 0.20 — which is what every submission
used and what the seeds encode).

**Why it matters.** Making QC searchable is defensible — it is a real tuning choice — but it means
the optimizer can select a MAF of 0.01, which on a few-hundred-line panel admits markers seen in
2–3 individuals. Those contribute almost nothing to relatedness and inflate the apparent marker
count. Whether the search will exploit this depends on whether the objective rewards it.

**Verdict.** `—`

> notes:
>
>

### Q28. Missingness and MAF are computed on the full population before filtering

**What.** `miss` and `af` are computed on the whole panel population, then both masks applied in
one subset.

**Where.** `R/pipeline.R:834–841`.

**Alternative.** Compute on the needed accessions only.

**Why it matters.** Same question as Q10, one level down: the QC decision has seen the focal
lines. The argument for it is the same (population-level estimates are the meaningful ones) and
the consequence is smaller (which markers survive, rather than the centring basis). Your verdict
on Q10 probably settles this one.

**Verdict.** `—`

> notes:
>
>

### Q29. Imputation is per-marker mean, optionally rounded

**What.** Missing dosages are filled with the marker mean (`mean`) or the rounded marker mean
(`mean_round`), computed on the full population. Choice is searchable.

**Where.** `R/pipeline.R:844–855`, `R/config_space.R:77`.

**Alternative.** Beagle or similar LD-aware imputation (Prediction5 bundled Beagle for exactly
this); or kNN on the GRM.

**Why it matters.** Mean imputation shrinks the imputed individuals toward the population mean,
which biases their relationships toward average and attenuates the GRM — the standard criticism.
`mean_round` is worse statistically (it forces a genotype call the data do not support) but
preserves integer storage, which the comment at `:826` shows is a memory decision. At
`max_missing` up to 0.50 a marker can be half-imputed. The interaction between a permissive
`max_missing` and mean imputation is, I think, the thing to look at here.

**Verdict.** `—`

> notes:
>
>

### Q30. Panels are grouped by marker overlap, not by protocol id

**What.** Two projects join the same "protocol group" when they share ≥ 95% of the smaller
panel's markers; grouping is single-linkage transitive.

**Where.** `R/pipeline.R:532–556`, `settings.R:192`.

**Alternative.** Group by T3 protocol id.

**Why it matters.** This is right for a reason worth confirming: `reference_t3_protocol_grouping`
records that "V2" and "v2.1" are the same assay scored against different reference genomes, so
protocol id over-splits. Single-linkage is the loose choice — a chain of panels each 95%
overlapping its neighbour can group two panels sharing far less. Whether that happens in practice
is checkable.

**Verdict.** `—`

> notes:
>
>

### Q31. Redundant projects are pruned within a group by accession overlap

**What.** Within a protocol group, if two projects share ≥ 90% of the smaller one's accessions,
one is dropped — preferring more accessions, then more markers.

**Where.** `R/pipeline.R:562–591`, `settings.R:194`.

**Alternative.** Merge them (taking the union of calls) rather than dropping one.

**Why it matters.** Dropping discards genotype calls that could have been used to resolve
missingness in the kept panel. The scoping to within-group is correct and explained
(`:558–561`) — across panels the same accessions on different markers are complementary.

**Verdict.** `—`

> notes:
>
>

### Q32. Panel choice maximizes the harmonic mean of focal and training coverage

**What.** With multiple panels and a single-panel kernel, pick the panel maximizing
`2·f_cov·t_cov/(f_cov + t_cov)` among those clearing both floors; if none clears, maximize focal
coverage alone.

**Where.** `R/pipeline.R:765–777`.

**Alternative.** Mean GBLUP reliability over the test lines (`c'P⁻¹c`), which the comment at
`:758` names as the exactly-right criterion and rejects on cost.

**Why it matters.** The harmonic mean is a reasonable proxy, and the reasoning in the comment is
sound (it saturates in the larger argument the way accuracy saturates in training size). But it
is still a *count*, and counts ignore relatedness: 200 unrelated training lines score the same as
200 close relatives. You have a reliability-based tool already
(`scripts/Analysis_Claude/reliability_pareto.R` computes `r²_j = c'P⁻¹c`), so the gap between
proxy and criterion is measurable on real panels if you think it is worth knowing.

**Verdict.** `—`

> notes:
>
>

### Q33. Marker thinning is global and uniform across panels

**What.** When covering projects together exceed the memory budget, *every* project gets the same
thinning factor, so small panels are thinned as hard as large ones.

**Where.** `R/pipeline.R:401–438`.

**Alternative.** Thin proportionally to size.

**Why it matters.** The reason for uniformity is stated and is a real constraint (`:395–397`):
panels merge on shared markers, so thinning them differently collapses the intersection. The
statistical cost is that a small panel can be thinned below the 50-marker floor and dropped
entirely. Note this is a *memory* parameter affecting a *statistical* outcome — which panels
survive — so the same configuration can behave differently on machines with different budgets.
That is worth knowing about when comparing runs across Ceres and your laptop.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 6 — Relationship matrices (subtask D)

The GRM itself, and the two ways multiple panels get combined. This is the densest chunk.

### Q34. VanRaden method 1, with population allele frequencies

**What.** `W = X[need,] - 2p`, `K = WW'/(2Σp(1-p))`, `p` from the full population.

**Where.** `R/pipeline.R:792–804`.

**Alternative.** VanRaden method 2 (scale each marker by its own `2p(1-p)`), or `rrBLUP::A.mat`.

**Why it matters.** Method 1 is the standard choice. Two things to confirm: (a) the comment at
`:785` claims this is *exactly* the `[need, need]` submatrix of the population GRM, which is true
because `K_ij` depends on other individuals only through `p` — worth verifying you agree; (b) the
explicit prohibition on `A.mat` (`:788`, LESSONS #11) is because `A.mat` expects {-1,0,1} and
drops alt-major markers, per `project_optimizer_grm_population`. Expect a diagonal of ~1.5–2 for
inbred wheat, not 1.

**Verdict.** `—`

> notes:
>
>

### Q35. A ridge is added to the diagonal, and it is searchable

**What.** `diag(K) <- diag(K) + ridge`, `ridge ∈ [1e-5, 1e-2]` log-uniform.

**Where.** `R/pipeline.R:700`, `R/config_space.R:76`.

**Alternative.** Fixed at a conventional 1e-4 (what the seeds use); or bending to the nearest
positive-definite matrix.

**Why it matters.** The ridge is doing two jobs — numerical conditioning and implicit shrinkage —
and only the first is what it is named for. At 1e-2 against a diagonal of ~1.8 it is a 0.5%
inflation, which is small; the concern is more that it is searchable at all, since the search can
use it to compensate for a badly-conditioned GRM rather than fixing the GRM.

**Verdict.** `—`

> notes:
>
>

### Q36. Under `em_combine`, each panel's GRM is standardized to unit mean diagonal before combining

**What.** `g / mean(diag(g))` per panel, then the ridge, then the EM combine.

**Where.** `R/pipeline.R:647–648`.

**Alternative.** Combine on the native scale.

**Why it matters.** Standardizing makes the panels commensurable, which the combiner needs. But
it discards a real difference: a panel with a higher mean diagonal has more inbred/homozygous
lines, and that is genetic information, not scale nuisance. Whether the combiner should see it is
a question about what `covariance_combiner` assumes.

**Verdict.** `—`

> notes:
>
>

### Q37. The ridge goes on each partial covariance, not only the combined matrix

**What.** `max(ridge, 1e-6)` is added to each panel's standardized GRM *before* the combine, and
then `ridge` again to the result at `:700`.

**Where.** `R/pipeline.R:648`, `:700`.

**Alternative.** Ridge only the result.

**Why it matters.** Necessary, because the EM combiner inverts the partials (LESSONS #21) — a
rank-deficient panel would fail outright. Note the ridge is therefore applied *twice* to an
`em_combine` kernel: once per partial, once on the output. Probably immaterial at these
magnitudes, but it means `ridge` does not mean quite the same thing across kernel methods.

**Verdict.** `—`

> notes:
>
>

### Q38. EM degrees of freedom come from an effective-sample-size measure, not accession counts

**What.** Each panel's weight in the Wishart-EM likelihood is
`(Σ√λ)²/Σλ` over positive eigenvalues (Galwey 2009's effective number of independent tests),
then re-centred on `em_df_mean = 60` with spread capped at `em_df_stdev = 15`.

**Where.** `R/pipeline.R:710–715` (`.effective_n`), `:721–727` (`.center_dfs`), `settings.R:199–200`.

**Alternative.** Accession count, or marker count, or a per-panel REML estimate.

**Why it matters.** This is the most substantive quant-gen modelling decision in the whole
pipeline and deserves the most time. The argument in the comment (`:651–654`) is that accession
count would weight a 2000-line panel 10:1 over a 200-line one, and markers are in LD so that
overstates its independent information; the effective-sample-size measure brings it to ~1.4:1.
Questions worth your verdict: is Galwey's measure the right notion of effective n for a
*relationship matrix* (it was derived for multiple testing)? Does re-centring on an arbitrary 60
with a spread cap of 15 destroy the information the measure was computed to capture — i.e. is the
ratio after `.center_dfs` still meaningfully the panels' relative information, or mostly the
constants? And is capping the spread at `min(sd_df, obs_sd)` a prior, a regularizer, or a fudge?

**Verdict.** `—`

> notes:
>
>

### Q39. Bridge accessions are retained through the combine and dropped after

**What.** Accessions genotyped in ≥ 2 protocol groups are kept in each panel's GRM through the
combine (even if not needed) and removed from the result.

**Where.** `R/pipeline.R:610–611`, `:676–679`, `:733–736`.

**Alternative.** Drop them first — which LESSONS #13 records collapses `em_combine` to
block-diagonal silently.

**Why it matters.** Correct, and the failure mode it prevents is severe and silent. Worth
confirming you agree that shared *rows* are the right stitching mechanism, and noting that with
zero bridges `em_combine` is block-diagonal — i.e. it asserts zero covariance between panels,
which for two panels of the same breeding program is badly wrong. The `min_bridge` parameter
(Q40) is what guards this.

**Verdict.** `—`

> notes:
>
>

### Q40. `focal_plus_onehop` admits a panel on as few as 1 bridge accession

**What.** A panel joins if it shares ≥ `min_bridge` accessions with the focal panel; searchable
on `[1, 5]`.

**Where.** `R/pipeline.R:510–521`, `R/config_space.R:66`.

**Alternative.** A floor well above 1.

**Why it matters.** At `min_bridge = 1`, one shared line determines the entire covariance between
two panels' blocks — a single-point estimate of a block-level parameter. The code comment
acknowledges this ("a barely-identified cross-panel block"). The simulated objective penalizes
`min_bridge = 1` (`R/evaluate.R:166` makes 2 optimal), which suggests the design intent is
understood, but on real data nothing stops the search choosing 1 if it scores well.

**Verdict.** `—`

> notes:
>
>

### Q41. The RKHS bandwidth is set from a 300-accession subsample of the population median distance

**What.** `theta = rkhs_theta / median(D²_ref)` where `D²_ref` is the squared distance matrix of
up to 300 randomly sampled population accessions. `rkhs_theta ∈ [0.2, 5]` log-uniform.

**Where.** `R/pipeline.R:685–693`.

**Alternative.** Full-population median (O(n²)); or the median of the *needed* accessions.

**Why it matters.** Two things. The subsample is drawn with the ambient RNG and is not seeded, so
the same configuration on the same trial can get a slightly different bandwidth on each
evaluation — a source of within-configuration variance that is not the trial and not the
phenotype. (`LESSONS` records the same class of bug being fixed for the stability gate's
resampling.) And normalizing by the population median means `theta` is panel-relative, which is
the stated intent, but ties the kernel to which 300 lines were drawn.

**Verdict.** `—`

> notes:
>
>

### Q42. `.merge_markers` falls back to the largest panel when the shared marker set is under 50

**What.** Merging panels intersects their marker sets; if fewer than 50 markers are shared, it
silently returns the panel with the most *accessions* instead.

**Where.** `R/pipeline.R:808–821`.

**Alternative.** Fail, or return the panel with the most markers.

**Why it matters.** The fallback changes the kernel from "merged across panels" to "one panel",
which is a different configuration from the one requested, recorded under the requested
configuration's hash. And it selects on accession count while the thing that failed was marker
count. Same class of issue as Q22: the store attributes a result to a configuration that did not
run.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 7 — Model fitting and prediction (subtasks E, F)

### Q43. The backbone is GBLUP with a single genomic variance component

**What.** All three subtask-E methods reach `rrBLUP::mixed.solve(y, K = Ktt)` or an equivalent
ridge solution when the G+E path is off or unavailable.

**Where.** `R/pipeline.R:862–899`.

**Alternative.** Multi-kernel (additive + dominance + epistasis), or Bayesian alphabet.

**Why it matters.** Single additive kernel is the right default for wheat yield. Note the
consequence for the search space: `model.method` has three values but two of them collapse to the
same code path unless `sommer` is installed *and* `include_E = "yes"` *and* the fit succeeds —
and the fallback at `:869` is silent. So `gblup_rrblup`, `gblup_sommer_GE(include_E="no")` and
`rkhs(include_E="no")` are one configuration under three hashes.

**Verdict.** `—`

> notes:
>
>

### Q44. Three ways to choose lambda, and they are not estimating the same thing

**What.** `reml` (rrBLUP's REML estimate of `σ²e/σ²u`), `fixed` (a searchable constant on
`[1e-2, 1e2]`), or `loo` (minimize leave-one-out PRESS over a 30-point log grid `1e-4` to `1e4`).

**Where.** `R/pipeline.R:871–898`, `:920–934`.

**Alternative.** REML only.

**Why it matters.** The justification at `:878–880` is that REML is optimal if the model is
correct and the model here is *not* (block-diagonal or EM-stitched GRM, phenotypes pooled over
trials with heterogeneous error variances), so LOO — which shrinks harder under
misspecification — is worth having. I find that argument sound and would like your view. Note the
`loo` grid extends to `1e4`, far beyond any plausible variance ratio, and at the extreme the
prediction is essentially the mean.

**Verdict.** `—`

> notes:
>
>

### Q45. The LOO is exact, via the PRESS identity, not by refitting

**What.** `H = K(K + λI)⁻¹`; LOO residual `= r_i/(1 - h_ii)`. One solve per grid point.

**Where.** `R/pipeline.R:916–933`.

**Alternative.** Actually refit n times.

**Why it matters.** The identity is correct for a linear smoother, and this is one. Two details
to check: `yc` must be pre-centred for the identity to hold (it is — `:895` passes `y - mean(y)`,
and the comment at `:918` flags that re-centring inside the loop would break it), and
`denom[abs(denom) < 1e-10] <- 1e-10` turns an interpolated point into a 1e20 squared residual,
which will dominate the MSE and effectively veto that λ. Whether vetoing is the right behaviour
there is a judgement call.

**Verdict.** `—`

> notes:
>
>

### Q46. LOO is computed on training lines only, ignoring trial structure

**What.** The LOO drops one *accession* at a time from the pooled training target vector. The
targets are already cross-trial aggregates, so trial structure is invisible to it.

**Where.** `R/pipeline.R:895`, `:920`.

**Alternative.** Leave-one-trial-out, which matches the actual prediction task (a new trial).

**Why it matters.** This is the deeper version of Q44. Leave-one-accession-out tunes λ for
predicting a *new line in the same trials*; the task is predicting *the same or new lines in a
new trial*. Those have different optimal shrinkage, and LOO will generally under-shrink relative
to what the real task needs. Prediction4 used this method and grid, so the seed is faithful.

**Verdict.** `—`

> notes:
>
>

### Q47. The sommer G+E model fits study as a random effect alongside the genomic kernel

**What.** `mmer(value ~ 1, random = ~ vsr(germplasm_name, Gu = Kg) + study_id)` on one row per
(study, accession) BLUE.

**Where.** `R/pipeline.R:936–952`.

**Alternative.** A genuine G×E term (`vsr(germplasm_name:study_id)` or a reaction-norm kernel).

**Why it matters.** This is **G + E, not G×E** — the model has a main effect for environment and a
main effect for genotype, with no interaction term. So `include_E = "yes"` buys a better estimate
of the genotype main effect by blocking out environment; it does *not* model
genotype-by-environment interaction, despite the method name `gblup_sommer_GE` and the
`ge_weighting` knob in subtask B suggesting otherwise. Worth being explicit about, because it
means **nothing in this pipeline models crossover G×E** — the one thing a Predictathon across 9
diverse environments might most want.

**Verdict.** `—`

> notes:
>
>

### Q48. The sommer path uses per-(study, accession) means, not the BLUEs built in subtask B

**What.** `.fit_sommer_GE` recomputes its own input as
`group_by(study_id, germplasm_name) |> summarise(mean(value))` from the raw `train_obs` —
bypassing whatever `pheno_prep.method` produced.

**Where.** `R/pipeline.R:939–942`.

**Alternative.** Pass the subtask-B per-trial values through.

**Why it matters.** When the sommer path runs, subtask B's method choice is partly discarded:
outlier removal and standardization still applied (they mutate `obs`, not `train_obs`)… actually
no — they mutate the local `obs` inside `build_targets`, and `train_obs` reaches `train_model`
unmodified from `R/pipeline.R:42`. So on the sommer path, **outlier removal, standardization,
BLUE estimation and G×E weighting are all bypassed**. That makes `pheno_prep.*` nearly inert for
any configuration that successfully takes the sommer branch, while the store still records those
parameters as part of the configuration. I flag this as the most likely genuine defect in the
inventory, but it is your call whether the behaviour is wrong or merely surprising.

**Verdict.** `—`

> notes:
>
>

### Q49. Prediction is the conditional expectation through the kernel

**What.** `cond_expectation`: `μ + K21 K11⁻¹ u`, falling back to `MASS::ginv` if `K11` is
singular. `direct_blup`: the model's own random effect for the focal lines, which only exists on
the sommer path; otherwise it falls back to `cond_expectation` and notes it once.

**Where.** `R/pipeline.R:964–992`.

**Alternative.** Solving the full mixed-model equations with the test lines included as missing
observations.

**Why it matters.** `K21 K11⁻¹ u` is the standard GBLUP prediction and is correct. Note that `u`
is already `K11(K11 + λI)⁻¹ y_c`, so the composite is `K21(K11 + λI)⁻¹ y_c` — the `K11⁻¹` and the
`K11` cancel analytically but are computed separately, which on an ill-conditioned `K11` is
numerically worse than the algebraically equivalent single solve. Worth a verdict on whether
that is worth tidying.

**Verdict.** `—`

> notes:
>
>

### Q50. Below `min_overlap` training lines, the prediction is a constant

**What.** If `length(train_in) < predict_post.min_overlap` (searchable `[3, 15]`), every test
line is predicted `mean(targets)`.

**Where.** `R/pipeline.R:959–962`.

**Alternative.** Decline the task as infeasible.

**Why it matters.** Two things, both checked. First, it returns a constant vector, which
`score_predictions` then rejects as `constant`/no variance (Q6) — so this "fallback" cannot
produce a scoreable prediction at all. Second, it is **dead code in the real pipeline**:
`min_overlap` tops out at 15 (`R/config_space.R:104`) while `run_pipeline` has already declined
the task if `train_in < min_train_acc = 20` (`R/pipeline.R:76`, `settings.R:225`), so the branch
cannot be entered unless `min_train_acc` is lowered below 15. It is live in `simulate` mode only
through `.sim_true`, which does not model it. So `predict_post.min_overlap` is a searchable
parameter with no effect — one more case of a configuration dimension that does not change
behaviour (cf. Q65).

**Verdict.** `—`

> notes:
>
>

### Q51. Seeds approximate the submissions, with five documented gaps

**What.** The five Predictathon submissions are encoded as seed configurations; `seeds.R:34–42`
lists what the search space cannot express.

**Where.** `R/seeds.R:43` onward, and the gap list at `:34–42`.

**Alternative.** Extend the space to cover them.

**Why it matters.** The gaps are: P2/P4 applied no trial-level exclusion; P3 took a *union* of two
top-15 lists where the space offers a top-k on the *sum*; P3 chose panels by greedy set-cover;
P2's ridge was below the `lambda_fixed` floor; P5 fitted location and year as *fixed* effects
under CV0 and no method does that. These matter because the headline comparison is
"optimized vs submissions", and the submission arm is the seeds, not the submissions. The
Prediction3 encoding is the loosest (per `project_prediction3_cv0_cv00_selection`, the repo Rmd
does not match the submission either).

**Verdict.** `—`

> notes:
>
>

---

# Chunk 8 — Score aggregation across trials

How many (config, trial) correlations become one number per configuration. This is the layer
your reliability–size work already touches.

### Q52. Correlations are Fisher z-transformed before averaging

**What.** `z = atanh(clamp(r, ±0.999))`, averaged, and back-transformed with `tanh`.

**Where.** `R/optimizer.R:151` (`.to_z`), aggregation at `.fisher_weights`/`aggregate_scores`.

**Alternative.** Average the correlations directly.

**Why it matters.** Standard and correct — correlations are not additive and their sampling
variance depends on their magnitude. The clamp at ±0.999 bounds z at ±3.8, which only binds on a
near-perfect correlation.

**Verdict.** `—`

> notes:
>
>

### Q53. The estimator is a crossed random-effects model, not a mean

**What.** `lmer(z ~ 1 + (1|trial_id) + (1|config_hash), weights = w)`. The configuration's score
is its BLUP, back-transformed.

**Where.** `R/optimizer.R:398–455`.

**Alternative.** The weighted pooled mean, which is kept alongside as `pooled`.

**Why it matters.** The justification (LESSONS #19) is that trials vary far more than
configurations, so a configuration that happened to draw easy trials outranks a better one that
drew hard ones. Blocking trials is clearly right. The shrinkage is the part to form a view on:
the comment at `:424` states that with `sd_config = 0.015` and `sd_resid = 0.068`, the BLUP puts
weight 0.09 on the data at n = 2 and 0.54 at n = 24 — so **the reported `se` is ~90% prior at the
median configuration**. Shrinkage is right for ranking; whether a 90%-prior interval should also
be what gates replication and parenthood is the question.

**Verdict.** `—`

> notes:
>
>

### Q54. Weights are two precisions in series, not Fisher's n−3

**What.** `1/w = 1/(n_test − 3) + 1/weight_cap`, with `weight_cap = 50`.

**Where.** `R/optimizer.R:118–133`, `settings.R:242–253`.

**Alternative.** Fisher's `n − 3` (i.e. `cap = Inf`).

**Why it matters.** The second term is config×trial interaction, which does not shrink as the
trial grows, so it caps the weight a large trial can earn. The empirical justification is that
unit-weight `sd_resid` should be 1 if `n−3` were the whole variance and it came out at 4.7
(`dev/calibrate_weights.R`, LESSONS #36). That is a real measurement and the fix is principled.
The cap value of 50 means a trial of ~53 test lines gets half the weight `n−3` would give it, and
an infinite trial gets the weight of a 53-line one. Worth checking 50 against your own sense of
how large config×trial interaction is for yield.

**Verdict.** `—`

> notes:
>
>

### Q55. There is no config×trial interaction term, so `sd_resid` confounds two things

**What.** The model has no `(1|config:trial)` term. The comment at `:428` states this explicitly:
`sd_resid` confounds config×trial interaction with measurement noise, and they are not
separately identifiable without replicating a (config, trial) cell, which the design avoids.

**Where.** `R/optimizer.R:426–431`.

**Alternative.** Replicate some cells deliberately to identify the interaction.

**Why it matters.** This is a design decision with a clear statement of its cost, which is the
right way to make one. But note the circularity with Q54: `weight_cap` is meant to represent the
interaction variance, and it was calibrated from `sd_resid`, which confounds the interaction with
noise. So the cap is partly absorbing noise. Deliberately replicating a handful of cells would
break the confound — `duplicate_cells` currently counts them as a defect.

**Verdict.** `—`

> notes:
>
>

### Q56. `sd_config` is pinned from a reference population of randomly-drawn configurations

**What.** By default (`sd_config_source = "reference"`) the prior SD for the config BLUPs is
estimated on the randomly-drawn reference population, not on everything the search has evaluated,
and then handed to the fit as a known constant.

**Where.** `R/optimizer.R` `.reference_sd_config()`, `aggregate_scores` pin at `:85–90`;
rationale in `docs/SEARCH_ALGORITHM.md` §11 and `docs/LESSONS.md` #40, #44.

**Alternative.** The fit's own REML estimate over all evaluated configurations.

**Why it matters.** The reasoning (LESSONS #40) is that the search has already *narrowed* the
population it evaluates, so `sd_config` fitted on it understates the true between-configuration
variance — an evaluated-set selection effect. That is a genuine and well-identified problem. The
cost is that the prior is then a constant with no allowance for its own uncertainty, estimated on
20-odd configurations with 2 rows each. There is a resampling gate (reject the pin if `sd_config`
collapses to 0 in > 25% of drop-a-third refits) which guards the worst case. This is a chain of
three non-obvious statistical decisions and is worth the most time after Q38.

**Verdict.** `—`

> notes:
>
>

### Q57. A boundary REML fit is detected by conditioning, not by `sd_config > 0`

**What.** Past a precision ratio `R > 1000` the configuration effects are recomputed from
trial-adjusted deviations rather than rescaled, because a REML fit at the boundary returns ~6e-17
rather than an exact 0 — which passes `> 0` while carrying no significant figures.

**Where.** `R/optimizer.R` `.blup_scores` route B; `docs/LESSONS.md` #44.

**Alternative.** Test `sd_config > 0`.

**Why it matters.** The failure this avoids is silent and total (every configuration tied at the
grand mean while the `se` looks healthy). Worth confirming the threshold choice and that route B's
analytic `se` — which is the one-way form, and runs a few percent low — is acceptable there.

**Verdict.** `—`

> notes:
>
>

### Q58. Scores are aggregated within a (domain × scheme) slice only

**What.** Before anything is aggregated, the store is filtered to the run's pinned trial universe,
its CV scheme, and its build. CV0 and CV00 are never pooled.

**Where.** `choose_config`'s three filters (`filter_evals_to_universe`, `_to_scheme`, `_to_build`).

**Alternative.** Pool across schemes with scheme as a fixed effect.

**Why it matters.** Right — CV0 and CV00 are different tasks and can have different optima (the
simulated world models this at `R/evaluate.R:193`, and Prediction5 submitted different models per
scheme). The cost is statistical power: each slice carries its own evidence, and the thin slices
are where `sd_ref` fails to fit.

**Verdict.** `—`

> notes:
>
>

### Q59. Failed evaluations count toward n but not toward the mean

**What.** A configuration that only ever failed gets `mean_score = NA`; `n` counts all rows,
`n_ok` counts usable ones.

**Where.** `R/optimizer.R` `aggregate_scores` (`n`, `n_ok`).

**Alternative.** Penalize infeasibility explicitly — a configuration that fails on half the
trials is worse than one that works everywhere, and the current scheme does not say so.

**Why it matters.** Feasibility is a real property of a pipeline and is currently invisible to the
ranking. A configuration that succeeds on 3 of 20 trials with a high correlation can outrank one
that succeeds on all 20 slightly lower. For choosing a pipeline to *deploy*, that seems like the
wrong ordering — but it depends whether infeasibility is a property of the configuration or of
the trial.

**Verdict.** `—`

> notes:
>
>

---

# Chunk 9 — What the search actually optimizes

The outer loop. These are not quantitative-genetics decisions in themselves, but they decide
which quant-gen question gets answered.

### Q60. The objective is mean predictive ability over a domain of trials, not per-trial

**What.** One configuration is selected per (domain, scheme); its score is the trial-blocked mean
over the domain's trials.

**Where.** `settings.R:407` (`target_domain`), aggregation per Q53.

**Alternative.** Per-trial selection (which configuration for *this* trial), which is closer to
what a breeder deploying on one trial wants.

**Why it matters.** The premise, stated in `docs/EVALUATION.md:153`, is "the best pipeline for a
domain is what you deploy on a *new* trial from that domain". That is a defensible framing and
makes the trial random effect the right device. It also means the answer is a domain-level
recommendation and cannot be read as "use this pipeline on 25SVREC".

**Verdict.** `—`

> notes:
>
>

### Q61. Trials are sampled from the domain, not enumerated

**What.** Each evaluation draws a trial from the run's pinned universe; configurations are not
evaluated on a common set.

**Where.** `sample_real_trial`, trial replication settings.

**Alternative.** A fixed panel of trials for every configuration (a balanced design).

**Why it matters.** Unbalanced by construction, which is why the trial random effect is
load-bearing (Q53) and why `sd_adj` exists. A balanced design would make comparisons direct and
remove the need for most of chunk 8's machinery, at the cost of flexibility. Worth a verdict on
whether the imbalance is worth what it buys.

**Verdict.** `—`

> notes:
>
>

### Q62. Trials need ≥ 30 genotyped accessions to enter the universe

**What.** `min_trial_acc = 30`.

**Where.** `settings.R:223`.

**Alternative.** A higher floor.

**Why it matters.** It is a run-defining key, so changing it starts a new run — which is correct,
since it changes what population is being optimized over. Note the interaction with `min_test_acc
= 10`: a 30-accession trial can contribute a score on 10 test lines, with the SE from Q5.

**Verdict.** `—`

> notes:
>
>

### Q63. A focal trial needs ≥ 3 training trials

**What.** `min_train_trials = 3`.

**Where.** `settings.R:224`, enforced `R/pipeline.R:37`.

**Alternative.** More.

**Why it matters.** Three trials is enough to fit a trial effect in `two_stage_blup` but not to
estimate between-trial variance with any precision. Configurations that depend on cross-trial
structure are being evaluated at the edge of identifiability.

**Verdict.** `—`

> notes:
>
>

### Q64. The simulated world is where the search algorithm is validated

**What.** `tests/test_sim_loop.R` runs the whole search against `.sim_true()`, a hand-specified
deterministic objective with known optima, and asserts the surrogate search beats random search
and the seeds.

**Where.** `R/evaluate.R:143–204`, `tests/test_sim_loop.R`.

**Alternative.** No such test (which is where most pipelines of this kind sit).

**Why it matters.** This is the strongest trustworthiness artifact in the project and the thing
that most answers "was it built in one swoop without testing" — the search provably finds known
optima. The limit, worth stating plainly: the simulated objective encodes *my* understanding of
which quant-gen choices should matter (`.sim_true` gives `two_stage_blup` 0.14, `raw_mean` 0.03,
and so on). It tests the *search*, not the *science*. If the real objective has a different
structure, the test still passes. So a verdict here is really a verdict on whether `.sim_true`'s
encoded effect sizes are plausible — and if they are badly wrong, the test is weaker than it looks.

**Verdict.** `—`

> notes:
>
>

### Q65. Reference configurations are drawn uniformly from the configuration space

**What.** The reference population (which sets the `sd_config` prior, Q56) is drawn by uniform
sampling of methods and parameters from `SUBTASKS`.

**Where.** `R/config_space.R` `.sample_param`, `fresh_random`.

**Alternative.** A space-filling design (Latin hypercube, Sobol).

**Why it matters.** Uniform sampling of a 6-subtask space with conditional parameters is not
uniform over *behaviours* — methods with more applicable parameters get more distinct
configurations, and a parameter that is sampled but ignored (`lambda_fixed` when
`lambda_select != "fixed"`) creates configurations that differ in the store but not in behaviour.
That inflates the apparent configuration count and, since `sd_config` is estimated on this
population, could bias the prior downward by including behaviourally-identical configurations as
if they were distinct draws. Related to Q22, Q42 and Q43, which are the other places one behaviour
wears several hashes.

**Verdict.** `—`

> notes:
>
>

### Q66. The holdout test compares the optimizer's pick against the seeds on untouched trials

**What.** Held-out trials are excluded from the run's pinned universe; the optimized arm and the
seed arm are both evaluated there and compared with a trial-blocked model.

**Where.** `dev/holdout_test.R`, `dev/collate_holdout.R`, `dev/HOLDOUT.md`.

**Alternative.** No out-of-sample check.

**Why it matters.** This is the right experiment and the one that would detect most of what chunks
1–8 could get wrong. Current status as of 26 Dec: pooled optimized − seeds = −0.0120 z
(SE 0.0220, one-sided p 0.71) — i.e. **no detected advantage**, with a standard error wide enough
that a real effect of the size `sd_config` suggests would not be resolved. Three of the settings
tested only one optimized configuration. Whatever verdicts the rest of this inventory reaches,
this is the number that has to move, and it is the honest headline.

**Verdict.** `—`

> notes:
>
>

---

## Closing

Rankings and the list of probable defects are at the top, under
[What I found while writing it](#what-i-found-while-writing-it), so they are visible before you
start rather than after. When every chunk is `done`, the useful next step is to turn the `CHANGE`
and `ASK` verdicts into a single list and decide which are worth acting on before the next
optimizer run — a `CHANGE` in chunks 1, 2 or 8 invalidates stored evaluations, while one in
chunks 3–7 only changes what future configurations mean.
