# Portable root (override with environment variable R1_ROOT)
: "${R1_ROOT:=.}"
#!/usr/bin/env bash
set -euo pipefail
P="$1"
[[ ! -e "$P/results/08_RdRP_core.faa" && ! -e "$P/results/09_RdRP_id65_membership.tsv" ]] || { echo 'Existing RdRp outputs; do not overwrite'; exit 1; }
if [[ -s "$P/delta/results/06_three_source_RNA_final.fasta" ]]; then
    export RDRP_HMM=HPC_ROOT/source/VirusMarker_HMM/rdrpscan_full.hmm
    [[ -s "$RDRP_HMM" ]]
    sha256sum "$RDRP_HMM" > "$P/logs/RDRP_HMM_SHA256.txt"
    bash "$P/delta/scripts/08_extract_RdRP.sh"
fi
python3 - "$P" <<'PY'
import sys
from pathlib import Path
p=Path(sys.argv[1]);sys.path.insert(0,str(p.parent/'scripts'))
from importlib import import_module
m=import_module('01_prepare')
rna=m.faindex(p/'results/06_three_source_RNA_final.fasta'); reused=m.faindex(p/'input/08_RdRP_core_reused.faa'); delta=m.faindex(p/'delta/results/06_three_source_RNA_final.fasta');
newfile=p/'delta/results/08_RdRP_core.faa'; m.req(not delta or newfile.is_file(),'Delta extraction output missing'); new=m.faindex(newfile) if newfile.exists() else {}
m.req(set(new)<=set(delta) and not(set(reused)&set(new)) and set(reused)<=set(rna),'Invalid old/new core mapping')
records={}
for f in [p/'input/08_RdRP_core_reused.faa',newfile]:
    if f.exists():
        for sid,lines in m.fasta(f):records[sid]=lines
m.req(bool(records) and set(records)==set(reused)|set(new),'No or invalid RdRp proteins')
with (p/'results/08_RdRP_core.faa').open('wb') as o:
    for sid in sorted(records):o.writelines(records[sid])
m.write(p/'results/08_RdRP_reuse_QC.tsv',['metric','value'],[dict(metric=k,value=v) for k,v in dict(RNA_input_n=len(rna),old_core_reused_n=len(reused),new_RNA_searched_n=len(delta),new_core_n=len(new),total_core_n=len(records)).items()])
PY
bash "$P/scripts/09_run_RdRP_threshold.sh" 65
printf 'selected_identity_percent\t65\nselection_rule\tR1_prespecified_original_threshold\n' > "$P/results/10_RdRP_threshold_selected.txt"
python3 "$P/scripts/11_finalize_selected_RdRP.py"
