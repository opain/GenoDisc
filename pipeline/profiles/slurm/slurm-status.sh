#!/bin/bash
# Called by Snakemake as `slurm-status.sh <jobid>`. Must print exactly one of
# running/success/failed to stdout - nothing else.
#
# sacct queries the SLURM accounting DB (slurmdbd). That service can briefly
# refuse connections ("Resource temporarily unavailable"), and Snakemake treats
# ANY non-zero exit from this hook as "Failed to obtain job status", which aborts
# the ENTIRE workflow (not just the one job). So a single transient DB blip must
# not be fatal: retry a few times, and if sacct is still unreachable report
# "running" so Snakemake keeps polling instead of tearing the run down. Genuinely
# failed jobs are still caught once sacct responds; restart-times re-runs them.
#
# NOTE: intentionally NO `set -e` - a failing sacct must fall through to the
# retry/"running" logic below, not abort the script.
set -uo pipefail

jobid="$1"

state=""
for attempt in 1 2 3; do
  # On a sacct connection failure the substitution is empty / the pipeline exits
  # non-zero; either way `state` stays empty and we retry.
  state=$(sacct -j "$jobid" --format=State --noheader --parsable2 2>/dev/null | head -n1 | tr -d ' ') || true
  [ -n "$state" ] && break
  [ "$attempt" -lt 3 ] && sleep 5
done

case "$state" in
  COMPLETED)
    echo success
    exit 0
    ;;
  FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE)
    echo failed
    exit 0
    ;;
  *)
    # Empty (sacct unreachable after retries, or job not yet visible in
    # accounting), RUNNING/PENDING, or any unexpected state: not conclusive on
    # its own - fall through to the controller check below.
    ;;
esac

# sacct alone can hang the workflow forever: if slurmdbd loses a job's end
# record, sacct keeps reporting RUNNING (or nothing at all) long after the job
# finished, and Snakemake polls it until the orchestrator hits its time limit
# (k2587923_20261207_153110: ~30 child jobs finished at 20:35, orchestrator
# idled 18h and TIMEOUT). So ask the controller too. squeue is authoritative
# for live jobs; once a job has been purged from it (MinJobAge after ending)
# it answers "Invalid job id", and only then do we decide from the job's own
# Snakemake log.
sq_out=$(squeue -h -j "$jobid" -o %T 2>&1)
sq_rc=$?
sq_state=$(printf '%s\n' "$sq_out" | head -n1 | tr -d ' ')

if [ "$sq_rc" -eq 0 ]; then
  case "$sq_state" in
    COMPLETED)
      echo success
      ;;
    FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL|BOOT_FAIL|DEADLINE|PREEMPTED)
      echo failed
      ;;
    *)
      # Active (PENDING/RUNNING/COMPLETING/...) or empty - keep polling.
      echo running
      ;;
  esac
  exit 0
fi

case "$sq_out" in
  *"Invalid job id"*)
    # Gone from the controller but accounting never recorded the end. The
    # per-rule log (profile: --error=logs/slurm/{rule}/{rule}-{wildcards}-%j.err,
    # relative to the job dir = our cwd; {wildcards} can contain '/', hence
    # find) ends with "N of N steps (100%) done" only if the rule succeeded.
    # No log, or a log without it (crash, OOM kill, node loss) -> failed, so
    # restart-times retries it rather than the workflow waiting forever.
    log=$(find logs/slurm -name "*-${jobid}.err" -print -quit 2>/dev/null)
    if [ -n "$log" ] && grep -q 'steps (100%) done' "$log"; then
      echo "slurm-status: job $jobid purged from controller with sacct state '${state:-none}'; log shows success" >&2
      echo success
    else
      echo "slurm-status: job $jobid purged from controller with sacct state '${state:-none}'; no successful log (${log:-not found}) - treating as failed" >&2
      echo failed
    fi
    ;;
  *)
    # squeue itself failed (controller timeout etc.) - keep polling.
    echo running
    ;;
esac
