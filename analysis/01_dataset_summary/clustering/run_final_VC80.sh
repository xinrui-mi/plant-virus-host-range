# Portable root (override with environment variable R1_ROOT)
: "${R1_ROOT:=.}"
#!/usr/bin/env bash
# ==============================================================================
# Plants R1_final_v3 — final VC80 clustering (executed manually on the cluster; not resubmitted here)
# strictly reuse originally accepted parameters: cd-hit-est -c 0.80 -n 5 -G 0 -aS 0.80 -aL 0.80 -T 24 -M 20000
# Input = locked D2 FASTA (128 satellite sequences removed, 74733-128=74605sequences; see final_locked/)
# unique output directory, no overwrite of history; includes dedup/integrity checks and a completion flag
# ==============================================================================
set -euo pipefail

ROOT=HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source
OUT=$ROOT/three_source_revision_R1/5_analysis/R1_final_v3/VC80
IN=$ROOT/three_source_revision_R1/5_analysis/R1_final_v3/final_locked/D2_final.fasta
CDHIT=HPC_ROOT/.conda/envs/mxrconda/bin/cd-hit-est
# expected SHA256 of locked D2 FASTA (final_locked/D2_final.fasta.sha256）
SHA_FILE=$ROOT/three_source_revision_R1/5_analysis/R1_final_v3/final_locked/D2_final.fasta.sha256
DONE=$OUT/VC80.DONE
LOG=$OUT/run_final_VC80.log

mkdir -p "$OUT"

# --- dedup checks ---
if [ -f "$DONE" ]; then
  echo "SKIP: $DONE already exists. VC80 already completed. To force rerun, remove the DONE file manually." | tee -a "$LOG"
  exit 0
fi

# --- environment checks ---
[ -x "$CDHIT" ] || { echo "FATAL: cd-hit-est not executable: $CDHIT" >&2 | tee -a "$LOG"; exit 1; }
[ -f "$IN" ] || { echo "FATAL: input FASTA missing: $IN" >&2 | tee -a "$LOG"; exit 1; }

# --- input SHA256 check (avoid reading unfrozen/modified input) ---
if [ -f "$SHA_FILE" ]; then
  EXP_SHA=$(awk '{print $1}' "$SHA_FILE")
  ACT_SHA=$(sha256sum "$IN" | awk '{print $1}')
  [ "$ACT_SHA" = "$EXP_SHA" ] || { echo "FATAL: D2_final.fasta SHA mismatch. expected=$EXP_SHA actual=$ACT_SHA" >&2 | tee -a "$LOG"; exit 1; }
  echo "SHA_OK: D2_final.fasta sha256=$ACT_SHA" | tee -a "$LOG"
else
  echo "WARN: $SHA_FILE not found; proceeding without expected-SHA check" | tee -a "$LOG"
fi

N_IN=$(grep -c '^>' "$IN")
echo "START $(date '+%F %T') | input_headers=$N_IN | cd-hit=$( $CDHIT -h 2>&1 | head -1 )" | tee -a "$LOG"

# --- clustering (originally accepted parameters, 24 threads, 20 GB memory cap) ---
cd "$OUT"
"$CDHIT" -i "$IN" -o "$OUT/07_VC80_representatives.fasta" \
  -c 0.80 -n 5 -G 0 -aS 0.80 -aL 0.80 -T 24 -M 20000 \
  >>"$LOG" 2>&1

CLSTR="$OUT/07_VC80_representatives.fasta.clstr"
[ -s "$CLSTR" ] || { echo "FATAL: cd-hit clstr missing/empty" >&2 | tee -a "$LOG"; exit 1; }

# --- generate member table and QC (original parsing logic) ---
python3 - "$CLSTR" "$OUT/07_VC80_membership.tsv" "$OUT/07_VC80_QC.tsv" >>"$LOG" 2>&1 <<'PY'
import sys,re,csv
clstr,mem,qc=sys.argv[1:]
rows=[];cur=None
with open(clstr) as f:
    for line in f:
        line=line.rstrip()
        if line.startswith(">Cluster"):
            cur=int(line.split()[1]);continue
        if not line:continue
        m=re.search(r">(.+?)\.\.\.",line)
        if not m:raise RuntimeError(f"Cannot parse: {line}")
        rows.append((cur,m.group(1),line.endswith("*")))
clusters=sorted(set(x[0] for x in rows))
ids={raw:f"VC80_FINAL_{i:05d}" for i,raw in enumerate(clusters,1)}
reps={}
with open(mem,"w",newline="") as o:
    w=csv.writer(o,delimiter="\t")
    w.writerow(["vc80_final_id","raw_cluster_index","sequence_id","is_representative"])
    for raw,sid,isrep in rows:
        w.writerow([ids[raw],raw,sid,"TRUE" if isrep else "FALSE"])
        if isrep:
            if raw in reps:raise RuntimeError(f"Multiple reps in cluster {raw}")
            reps[raw]=sid
if len(reps)!=len(clusters):raise RuntimeError("Representative count != cluster count")
with open(qc,"w") as o:
    o.write("metric\tvalue\n")
    o.write(f"VC80_members\t{len(rows)}\n")
    o.write(f"VC80_clusters\t{len(clusters)}\n")
    o.write(f"VC80_representatives\t{len(reps)}\n")
print("VC80_members",len(rows));print("VC80_clusters",len(clusters))
PY

# --- integrity check ---
N_MEM=$(tail -n +2 "$OUT/07_VC80_membership.tsv" | wc -l | tr -d ' ')
[ "$N_MEM" -eq "$N_IN" ] || { echo "FATAL: membership rows ($N_MEM) != input headers ($N_IN)" >&2 | tee -a "$LOG"; exit 1; }

# --- SHA256 manifest + completion flag ---
cd "$OUT"
sha256sum 07_VC80_representatives.fasta 07_VC80_representatives.fasta.clstr \
  07_VC80_membership.tsv 07_VC80_QC.tsv > SHA256SUMS.txt
N_CLU=$(awk -F'\t' '$1=="VC80_clusters"{print $2}' "$OUT/07_VC80_QC.tsv")
echo "PASS $(date '+%F %T') | members=$N_MEM clusters=$N_CLU" | tee -a "$LOG"
touch "$DONE"
echo "VC80_FINAL_V3_COMPLETE" > "$OUT/COMPLETION_FLAG.txt"
