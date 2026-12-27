#!/bin/bash
# submit_reference.sh -- submit a REFERENCE-ONLY campaign: a multi-setting plan whose every step
# after the seeds draws a random configuration, for domains whose randomly-drawn population is
# too thin for .reference_sd_config() to return a value (docs/SEARCH_ALGORITHM.md section 11).
#
#   cd <repo>/scripts/Analysis_Claude/optimizer
#   ./container/submit_reference.sh --check     # diagnose only: submit nothing
#   ./container/submit_reference.sh --init      # write a starter plan, then edit it
#   ./container/submit_reference.sh             # submit
#
# Extra arguments go through to sbatch: --qos=debug, --ntasks=8, and so on.
#
# WHAT IT IS, MECHANICALLY. Four environment variables, a computed --time, and a call to
# submit_multiple.local.sh:
#
#   MULTIPLE_SETTINGS=<plan>              which settings run, in sequence
#   MULTI_SKIP_HOLDOUT=1                  no holdout test after each (and no 24 h reserve held)
#   OPTIMIZER_REFERENCE_ONLY=1            draw, never search
#   APPTAINERENV_OPTIMIZER_REFERENCE_ONLY=1   same, if the site defaults apptainer to --cleanenv
#   --time=<computed>                     from the plan, by tools/plan_multiple.R --time-needed
#
# THE ALLOCATION IS COMPUTED, AND A PLAN THAT CANNOT FIT IS NOT SUBMITTED. This script used to
# append a flat --time=1-00:00:00 whatever the plan asked for. On 2026-12-17 that bought ONE of
# four settings: the first window ran its 12 h, one worker then held the stop barrier for a
# further 8.25 h finishing a 22 h evaluation, and the driver refused to start setting 2 with
# under MULTI_MIN_OPT_HOURS left. --time now comes from the plan's own arithmetic -- windows,
# plus a per-setting stop-barrier allowance, against the plan's `max_wall_days` -- and when the
# total will not fit, the preflight says what to change and submits nothing. An explicit --time
# in the arguments still wins, and is warned about when it is shorter than the computed value.
#
# Four of the files this needs are GITIGNORED, so a fresh checkout on a cluster has none of
# them, and a missing one fails in a way that looks like nothing happened: submit_multiple.local.sh
# (your account and sizing), optimizer.sif (the image), the settings.local.*.R the plan names,
# and .Renviron. --check names whichever is missing instead of letting sbatch or the job find out.

set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(dirname "$here")"
PLAN_NAME="${PLAN_NAME:-multiple_settings.reference.R}"
plan="$repo/$PLAN_NAME"

mode=submit
args=()
for a in "$@"; do
  case "$a" in
    --check) mode=check ;;
    --init)  mode=init ;;
    # The whole leading comment block, not a line range: a range goes stale the moment the
    # header grows and truncates the help mid-sentence.
    -h|--help) awk 'NR>1 && /^#/ { print; next } NR>1 { exit }' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) args+=("$a") ;;
  esac
done

say()  { printf '  %s\n' "$1"; }
ok()   { printf '  ok    %s\n' "$1"; }
bad()  { printf '  FAIL  %s\n' "$1"; fails=$((fails + 1)); }
warn() { printf '  warn  %s\n' "$1"; }
fails=0

# ---- --init: a starter plan ------------------------------------------------
# The four settings whose randomly-drawn population was short on 2026-12-16 (3, 5, 7 and 12
# configurations against a n_random_reference_configs of 20). 24Crk is deliberately absent: it held
# 48 and 100 and already yields an estimate.
if [ "$mode" = init ]; then
  if [ -e "$plan" ]; then
    echo "$plan exists already -- edit it, or remove it first." >&2; exit 1
  fi
  cat > "$plan" <<'PLAN'
# multiple_settings.reference.R -- a REFERENCE-ONLY campaign, for container/submit_reference.sh.
#
# Not an optimization plan: with OPTIMIZER_REFERENCE_ONLY=1 every step after the seeds draws a
# random configuration or tops one up, so each window buys a randomly-drawn population and no
# search. `holdouts` is required by tools/plan_multiple.R and unused here (MULTI_SKIP_HOLDOUT=1).
#
# days_per_setting: ~4 evaluations per configuration, so clearing n_random_reference_configs = 20
# from a standing start is ~80 evaluations, under an hour on 22 workers. 0.25 d is generous on
# purpose -- a larger population also gives the stability check headroom, and that check is what
# refused two of these settings. Do not go below 0.1 d: MULTI_MIN_OPT_HOURS defaults to 2, and
# the driver refuses to start a setting with less than that left.
days_per_setting <- 0.25

# The --time this campaign is submitted with is computed from the three terms below, NOT from a
# fixed default. barrier_hours is the allowance per setting for the stop barrier: at the end of
# each window the driver waits for every worker to finish the evaluation it is inside, and on
# 0.9.0 rows the median evaluation is 9 min while 0.1% run past 34 h. max_wall_days is the site
# ceiling; a plan needing more than it is refused rather than submitted to die part-way.
#   Rscript tools/plan_multiple.R --file=multiple_settings.reference.R --skip-holdout --time-needed
barrier_hours <- 24
max_wall_days <- 21

setting_file_names_holdouts <- list(
  list(setting_file_name = "settings.local.25SVREC_CV0.R",
       holdouts = c("Big6_2025_SVREC", "Big6_2024_MAS")),
  list(setting_file_name = "settings.local.25SVREC_CV00.R",
       holdouts = c("Big6_2025_SVREC", "Big6_2024_MAS")),
  list(setting_file_name = "settings.local.YTUrb25_CV0.R",
       holdouts = c("YT_Urb_25", "YT_Addie_23")),
  list(setting_file_name = "settings.local.YTUrb25_CV00.R",
       holdouts = c("YT_Urb_25", "YT_Addie_23"))
)
PLAN
  echo "wrote $plan"
  echo "Check it, then submit:"
  echo "  Rscript tools/plan_multiple.R --file=$PLAN_NAME --check"
  echo "  ./container/submit_reference.sh"
  exit 0
fi

# ---- preflight -------------------------------------------------------------
echo "reference-only campaign preflight"
say "repo: $repo"

# .Renviron and OPTIMIZER_HOME. The same rules lib_submit_multiple.sh applies, checked here so
# the message names the file rather than arriving as a bind or permissions error.
renv="$repo/.Renviron"
oh=""
if [ ! -f "$renv" ]; then
  bad ".Renviron missing -- cp .Renviron.example .Renviron, then set T3 credentials and OPTIMIZER_HOME"
else
  oh="$(sed -n 's/^[[:space:]]*OPTIMIZER_HOME[[:space:]]*=[[:space:]]*//p' "$renv" | tail -1 \
        | sed -e 's/^"//' -e 's/"$//' -e "s/^'//" -e "s/'$//" -e 's/[[:space:]]*$//')"
  case "$oh" in
    "")   bad "OPTIMIZER_HOME is not set in .Renviron" ;;
    *'$'*|'~'*) bad "OPTIMIZER_HOME must be a literal path, not '$oh' (R expands \${HOME} and ~; the shell read here does not)" ;;
    /*)   if [ -d "$oh" ]; then ok "OPTIMIZER_HOME $oh"
          else bad "OPTIMIZER_HOME $oh does not exist"; fi ;;
    *)    bad "OPTIMIZER_HOME must be absolute, got '$oh'" ;;
  esac
fi

# The gitignored four.
sub="$here/submit_multiple.local.sh"
if [ ! -f "$sub" ]; then
  bad "container/submit_multiple.local.sh missing (GITIGNORED -- never arrives by git pull)"
  say "      cp container/submit_multiple.local.sh.example container/submit_multiple.local.sh"
  say "      chmod +x container/submit_multiple.local.sh   # then set ACCOUNT"
elif [ ! -x "$sub" ]; then
  bad "container/submit_multiple.local.sh is not executable -- chmod +x it"
else
  acct="$(sed -n 's/^ACCOUNT=//p' "$sub" | tail -1)"
  if [ -z "$acct" ] || [ "$acct" = CHANGEME ]; then
    bad "ACCOUNT is unset or still CHANGEME in submit_multiple.local.sh"
    say "      sacctmgr -Pns show user format=account,defaultaccount"
  else
    ok "submit_multiple.local.sh, ACCOUNT=$acct"
  fi
fi

sif="${SIF:-$here/optimizer.sif}"
if [ -f "$sif" ]; then ok "image $(basename "$sif")"
else
  bad "no image at $sif (GITIGNORED -- the recipe is tracked, the 1-2 GB build is not)"
  say "      ./container/build.sh"
fi

# The plan, and every settings file it names -- those are gitignored too, and a plan naming one
# that is absent is the failure that reaches the job rather than the queue.
if [ ! -f "$plan" ]; then
  bad "no plan at $plan"
  say "      ./container/submit_reference.sh --init"
else
  ok "plan $PLAN_NAME"
  miss=0
  while read -r f; do
    [ -n "$f" ] || continue
    if [ -f "$repo/$f" ]; then ok "  settings file $f"
    else bad "  settings file $f named by the plan is MISSING (settings.local.*.R is gitignored)"; miss=$((miss + 1)); fi
  done < <(sed -n 's/.*setting_file_name[[:space:]]*=[[:space:]]*"\([^"]*\)".*/\1/p' "$plan")
  [ "$miss" -eq 0 ] || say "      copy them from wherever you wrote them; git pull will not bring them"
fi

# ---- the allocation, from the plan ----------------------------------------
# Computed HERE, in the preflight, so --check reports it and a plan that cannot fit is a FAIL
# rather than a job that dies part-way. tools/plan_multiple.R --time-needed prints one
# D-HH:MM:SS line on stdout and its breakdown on stderr, and exits non-zero when the plan
# exceeds its own max_wall_days.
#
# R lives in the IMAGE, not on the login node, so the computation is run through apptainer --
# the same R that will read this plan when the job starts. A host Rscript is the fallback, and
# may well lack tidyverse, so it is tried second. Neither available is a FAIL and not a guess:
# the whole point here is to stop defaulting the wall clock.
run_plan_r() {
  if [ -f "$sif" ] && command -v apptainer >/dev/null 2>&1; then
    apptainer exec --bind "$repo:$repo" "$sif" \
      bash -c "cd '$repo' && Rscript $*" && return 0
    return $?
  fi
  if command -v Rscript >/dev/null 2>&1; then
    # bash -c in BOTH branches, so the command string is quoted the same way either way: a
    # `cd` subshell would hand R the surrounding single quotes as part of the file name.
    bash -c "cd '$repo' && Rscript $*" && return 0
    return $?
  fi
  return 127
}

PLAN_TIME=""
if [ -f "$plan" ]; then
  # lib_apptainer.sh puts apptainer on PATH where the site needs `module load`; a failure here
  # is not fatal, because the host-Rscript fallback below may still work.
  . "$here/lib_apptainer.sh" 2>/dev/null || true
  ensure_apptainer >/dev/null 2>&1 || true
  # stdout is captured, stderr is not: the breakdown (and the refusal, when there is one)
  # reaches the terminal as it is produced, and only the --time value lands in the variable.
  PLAN_TIME="$(run_plan_r "tools/plan_multiple.R --file='$PLAN_NAME' --skip-holdout --time-needed" || true)"
  PLAN_TIME="$(printf '%s' "$PLAN_TIME" | tr -d '[:space:]')"
  case "$PLAN_TIME" in
    [0-9]*-[0-9][0-9]:[0-9][0-9]:[0-9][0-9]) ok "allocation from the plan: --time=$PLAN_TIME" ;;
    "") bad "could not compute the allocation from $PLAN_NAME -- nothing submitted"
        say "      the message above says why; re-run it yourself with"
        say "      Rscript tools/plan_multiple.R --file=$PLAN_NAME --skip-holdout --time-needed" ;;
    *)  bad "plan_multiple.R --time-needed returned '$PLAN_TIME', which is not an sbatch --time" ;;
  esac
fi

[ -d "$oh/logs" ] || [ -z "$oh" ] || warn "no $oh/logs yet -- the submit wrapper creates it"

# Neither a plan nor an optimizer job may be running: --dependency=singleton holds a second
# t3multi behind the first, and t3opt is NOT held back while wanting the same node-local store.
if command -v squeue >/dev/null 2>&1; then
  running="$(squeue -u "${USER:-$(id -un)}" -h -o '%j %T' 2>/dev/null | grep -E 't3multi|t3opt' || true)"
  if [ -n "$running" ]; then
    warn "already queued or running -- a second t3multi waits on singleton, and t3opt shares the store:"
    printf '        %s\n' "$running"
  else
    ok "no t3multi or t3opt in the queue"
  fi
else
  warn "no squeue here, so this is not the submit host"
fi

echo
if [ "$fails" -gt 0 ]; then
  echo "$fails problem(s) -- nothing submitted."
  exit 1
fi
echo "preflight clean."

if [ "$mode" = check ]; then
  echo "--check: stopping here. Validate the plan's contents too:"
  echo "  Rscript tools/plan_multiple.R --file=$PLAN_NAME --check"
  exit 0
fi

# ---- submit ----------------------------------------------------------------
export MULTIPLE_SETTINGS="$plan"
export MULTI_SKIP_HOLDOUT=1
export OPTIMIZER_REFERENCE_ONLY=1
export APPTAINERENV_OPTIMIZER_REFERENCE_ONLY=1

# submit_multiple.local.sh asks for 3 weeks, which is right for an optimization campaign and
# wrong for this one in both directions -- it would queue behind everything, and a flat default
# in its place is what truncated the 2026-12-17 campaign. sbatch takes the LAST --time, and
# lib_submit_multiple.sh puts "$@" after its own, so appending the plan's own figure overrides
# TIME without editing the gitignored file. A --time in the arguments still wins.
case " ${args[*]-} " in
  *" --time"*)
     own="$(printf '%s\n' ${args[@]+"${args[@]}"} | sed -n 's/^--time=//p' | tail -1)"
     warn "using your --time=$own rather than the plan's $PLAN_TIME"
     say "      the plan needs $PLAN_TIME; a shorter allocation drops its last settings"
     ;;
  *) args+=(--time="$PLAN_TIME")
     say "--time=$PLAN_TIME, computed from $PLAN_NAME (override by passing your own --time)" ;;
esac

echo "submitting:"
say "plan              $MULTIPLE_SETTINGS"
say "reference only    yes (every step after the seeds is a draw or a top-up)"
say "holdout tests     skipped, and no reserve held back"
[ "${#args[@]}" -eq 0 ] || say "sbatch extras     ${args[*]}"
echo
exec "$sub" ${args[@]+"${args[@]}"}
