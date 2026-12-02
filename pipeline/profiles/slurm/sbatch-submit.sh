#!/bin/bash
# Wrapper around `sbatch` for Snakemake's generic-cluster `cluster:` submit
# command. Mirrors slurm-status.sh's philosophy for the SUBMIT path.
#
# The SLURM controller (slurmctld) can briefly time out / refuse RPCs when it is
# overloaded (many concurrent orchestrators under one shared account). sbatch
# then exits non-zero with e.g.
#   "Batch job submission failed: Socket timed out on send/recv operation"
#   "Unable to contact slurm controller (connect failure)"
# Snakemake treats ANY non-zero submit as a failed job, and restart-times is far
# too small to ride out a sustained overload window - so a transient controller
# blip would abort the whole multi-hour run even though nothing is actually
# wrong (zero rules failed). A busy controller should mean "wait", not "fail".
#
# So: retry TRANSIENT controller/network failures with backoff; surface a
# GENUINE rejection (bad partition, quota, malformed jobscript) immediately so a
# real error isn't masked by endless retrying.
#
# On success `sbatch --parsable` prints "<jobid>[;<cluster>]" to stdout; this
# script passes that through UNCHANGED - Snakemake parses stdout for the job id,
# so stdout must carry nothing else. All diagnostics go to stderr.
#
# Invoked via `bash <script>` from the cluster: command because the CIFS mount
# doesn't reliably expose the execute bit (same reason as slurm-status.sh and
# run_genodisc.sh). No `set -e`: sbatch failures are handled explicitly below.
set -uo pipefail

# Transient conditions worth waiting out (matched case-insensitively against
# sbatch's stderr). Anything NOT matching is treated as a real rejection.
transient_re='Socket timed out|Unable to contact slurm controller|Connection timed out|Connection refused|Resource temporarily unavailable|slurm_persist_conn|Transport endpoint is not connected|try again|timed out on send/recv'

me="${USER:-$(whoami 2>/dev/null)}"

# The job's --job-name uniquely identifies this rule+wildcards target (Snakemake's
# cluster: line sets gd-{rule}-{wildcards}, which includes the GWAS and outdir).
# A "Socket timed out on send/recv" means sbatch couldn't READ the controller's
# reply - but the controller has usually already ACCEPTED the job. Blindly
# retrying then creates DUPLICATE SLURM jobs for the same rule (all writing the
# same outputs). So before any retry we look the job up by name; if it is already
# queued, the submit landed and we reuse that id instead of resubmitting.
job_name=""
_want_name=0
for a in "$@"; do
  if [ "$_want_name" -eq 1 ]; then job_name="$a"; _want_name=0; continue; fi
  case "$a" in
    --job-name=*) job_name="${a#--job-name=}" ;;
    --job-name)   _want_name=1 ;;
  esac
done

# Print the id of an already-queued job with this exact name (lowest id if a prior
# race left more than one), or nothing. Active states only: a job that already
# finished isn't a duplicate risk, so re-submitting it is correct. squeue is wrapped
# in `timeout` because the SAME controller overload that makes sbatch time out can
# make squeue hang - a hung lookup must never block the submit wrapper (it just
# means "can't confirm", and we fall through to the normal retry).
already_queued() {
  [ -n "$job_name" ] || return 0
  timeout "${GENODISC_SQUEUE_TIMEOUT:-20}" \
    squeue -h -u "$me" --name="$job_name" \
           --states=PENDING,RUNNING,CONFIGURING,COMPLETING,RESIZING,SUSPENDED \
           -o '%i' 2>/dev/null | grep -E '^[0-9]' | sort -n | head -1
}

max_attempts="${GENODISC_SBATCH_RETRIES:-15}"
attempt=1
while :; do
  err_file=$(mktemp)
  out=$(sbatch "$@" 2>"$err_file")
  rc=$?
  err=$(cat "$err_file"); rm -f "$err_file"

  if [ "$rc" -eq 0 ] && [ -n "$out" ]; then
    printf '%s\n' "$out"        # the external job id, for Snakemake
    exit 0
  fi

  if printf '%s' "$err" | grep -qiE "$transient_re"; then
    # The controller may have ACCEPTED the job before the reply timed out. Poll a
    # few times (squeue can lag a second or two after acceptance) before deciding
    # it didn't land - if it's there, reuse the id rather than submit a duplicate.
    for _probe in 1 2 3; do
      sleep 2
      landed=$(already_queued)
      if [ -n "$landed" ]; then
        echo "sbatch-submit: submit reply timed out, but job '${job_name}' is already queued as ${landed}; reusing it (avoids a duplicate)" >&2
        printf '%s\n' "$landed"
        exit 0
      fi
    done

    if [ "$attempt" -ge "$max_attempts" ]; then
      echo "sbatch-submit: controller still unreachable after ${attempt} attempts; giving up: ${err}" >&2
      exit 1
    fi
    sleep_s=$(( attempt * 5 )); [ "$sleep_s" -gt 30 ] && sleep_s=30
    echo "sbatch-submit: transient controller error (attempt ${attempt}/${max_attempts}), retrying in ${sleep_s}s: ${err}" >&2
    attempt=$(( attempt + 1 ))
    sleep "$sleep_s"
    continue
  fi

  # Non-transient failure (genuine rejection) or a zero exit with empty output:
  # surface it rather than loop forever on a real error. Never exit 0 here, or
  # Snakemake would read an empty job id.
  echo "sbatch-submit: submission failed (rc=${rc}), not a recognised transient error: ${err:-<no stderr>}" >&2
  [ "$rc" -eq 0 ] && rc=1
  exit "$rc"
done
