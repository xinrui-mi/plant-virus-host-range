# Portable root (override with environment variable R1_ROOT)
: "${R1_ROOT:=.}"
#!/usr/bin/env bash
# ==============================================================================
# Plants R1_final_v3 — final TaxID null999 (03A to 03B two-stage, 999 permutations, 12 threads)
#
# v4 submission guards (2026-12-13; submission layer only, no data/parameter/design change):
#   1) separate submission lock .submit.lock from run lock .run_lock
#   2) absolute script path + -cwd; execution goes through this script --execute -> locked wrapper
#   3) explicit queue/resources: -q cpu_tmp, -n 12, span[hosts=1]
#   4) mandatory SHA256 check of association / sequence tables; exit if missing
#   5) 999 permutations, original random seed, edge-swap rule and 12 threads all unchanged
#
# Usage:bash run_final_TaxID_null999.sh            # submit only (default)
#       bash run_final_TaxID_null999.sh --execute  # execution body (invoked only by LSF)
# ==============================================================================
set -euo pipefail

ROOT=HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source
A5=$ROOT/three_source_revision_R1/5_analysis
V3=$A5/R1_final_v3
LOCK=$V3/locked_v3
OUT=$V3/TaxID_null999
WRAP=$LOCK/scripts/taxid/03_taxid_null999.sh
ASSOC=$LOCK/02_formal_association_master_D2_final.tsv
SEQ=$LOCK/01_formal_sequence_master_D2_final.tsv
JOBNAME=R1v3_TaxID999
NTIMES=999

QUEUE=${R1_QUEUE:-cpu_tmp}
NTHREAD=${R1_NTHREAD:-12}
MEMMB=${R1_MEM_MB:-2000}
SCRIPT=$(readlink -f "$0")

MODE=${1:-submit}
mkdir -p "$OUT/logs"
LOG=$OUT/logs/run_final_TaxID_null999.log
say(){ echo "$*" | tee -a "$LOG"; }
die(){ echo "FATAL: $*" | tee -a "$LOG" >&2; exit 1; }

preflight(){
  [ -f "$WRAP" ] || die "executor missing: $WRAP"
  for f in "$ASSOC" "$SEQ"; do [ -f "$f" ] || die "locked table missing: $f"; done
  AEXP=$(awk '{print $1}' "$ASSOC.sha256"); [ -n "$AEXP" ] || die "$ASSOC.sha256 missing or empty"
  AACT=$(sha256sum "$ASSOC" | awk '{print $1}')
  [ "$AEXP" = "$AACT" ] || die "association table SHA mismatch expected=$AEXP actual=$AACT"
  SEXP=$(awk '{print $1}' "$SEQ.sha256"); [ -n "$SEXP" ] || die "$SEQ.sha256 missing or empty"
  SACT=$(sha256sum "$SEQ" | awk '{print $1}')
  [ "$SEXP" = "$SACT" ] || die "sequence table SHA mismatch expected=$SEXP actual=$SACT"
  say "INPUTS_OK assoc=$AACT seq=$SACT"
}

# ---------- 1) submission path: submission lock ----------
if [ "$MODE" = "submit" ]; then
  if [ -f "$OUT/TaxID_null999.DONE" ]; then say "SKIP: TaxID_null999.DONE already exists"; exit 0; fi
  if bjobs -J "$JOBNAME" 2>/dev/null | grep -qE '\b(RUN|PEND|PSUSP|USUSP|SSUSP)\b'; then
    die "job with same name $JOBNAME already running/queued; not resubmitting"
  fi
  if ! mkdir "$OUT/.submit.lock" 2>/dev/null; then die "$OUT/.submit.lock already exists（another submission in progress）"; fi
  trap 'rmdir "$OUT/.submit.lock" 2>/dev/null || true' EXIT
  preflight
  say "SUBMIT → bsub -q $QUEUE -n $NTHREAD -R span[hosts=1] -J $JOBNAME (03A→03B, $NTIMES permutations)"
  bsub -q "$QUEUE" -n "$NTHREAD" -R "span[hosts=1] rusage[mem=$MEMMB]" -J "$JOBNAME" \
    -cwd "$OUT" -o "$OUT/logs/lsf.%J.out" -e "$OUT/logs/lsf.%J.err" \
    "/bin/bash '$SCRIPT' --execute"
  say "submitted. Check bjobs -J $JOBNAME ；after completion, manually verify tables/qc before writing TaxID_null999.DONE"
  exit 0
fi
[ "$MODE" = "--execute" ] || die "unknown argument: $MODE"

# ---------- 2) execution path: run lock ----------
if ! mkdir "$OUT/.run_lock" 2>/dev/null; then die "$OUT/.run_lock already exists，another instance is running"; fi
trap 'rmdir "$OUT/.run_lock" 2>/dev/null || true' EXIT
[ "$(nproc)" -ge "$NTHREAD" ] || die "current node core count $(nproc) < $NTHREAD"
preflight

bash "$WRAP" "$OUT" 2>&1 | tee -a "$LOG"
say "WRAPPER_RETURNED $(date '+%F %T')"
