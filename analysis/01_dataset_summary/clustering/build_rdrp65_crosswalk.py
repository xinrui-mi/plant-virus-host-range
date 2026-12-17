#!/usr/bin/env python3
"""RdRp65 operational-unit mapping unified (no re-clustering)+ OL472300.1 genus-level calibration label update.

verification conclusion:
  - 21_R1_sequence_unit_map.tsv rdrp_operational_cluster_id = RdRP65_FINAL_xxxxx（stable identifiers)
  - 13 formal sequence table / calibration table use rep-accession (or TS_nucl_xxxx) as the unit label
  - both exactly 1:1 same partition（1615 ↔ 1615，zero crossover); only the numbering scheme differs
  - 130 excluded sequences carrying an RdRp65 mapping = 0，so 27409/1615 unchanged; no re-clustering needed
Output:
  01_RdRp65_unit_crosswalk.tsv     unit level: canonical / alias / representative / member count / member count in final D2
  02_OL472300_genus_label_update.tsv per-field before/after correction
  03_RdRp65_mapping_QC.tsv          check items
"""
import csv, os
from collections import defaultdict, Counter

BASE = "PLANTS_R1_ROOT/outputs/R1_final_v3"
OUT = f"{BASE}/frozen_outputs_v3/rdrp65"
os.makedirs(OUT, exist_ok=True)

map_ = {r['sequence_id']: r for r in csv.DictReader(open(f"{BASE}/rd65/21_R1_sequence_unit_map.tsv"), delimiter='\t')}
seq_in = {r['sequence_id']: r for r in csv.DictReader(open(f"{BASE}/cluster_formal/01_formal_sequence_master_D2.tsv"), delimiter='\t')}
seq_fin = {r['sequence_id']: r for r in csv.DictReader(open(f"{BASE}/frozen_outputs_v3/01_formal_sequence_master_D2_final.tsv"), delimiter='\t')}
calib = {r['sequence_id']: r for r in csv.DictReader(open(f"{BASE}/rd65/04_RdRp65_per_sequence_calibration.tsv"), delimiter='\t')}
exc = set(x.strip() for x in open(f"{BASE}/frozen_outputs_v3/exclude_accessions_final.txt") if x.strip())

members = defaultdict(list)
for sid, r in seq_in.items():
    lab = r['rdrp_operational_cluster_id'].strip()
    if lab:
        members[lab].append(sid)

rows = []
bad_cross = 0
for lab, sids in members.items():
    fins = {map_[s]['rdrp_operational_cluster_id'] for s in sids}
    if len(fins) != 1:
        bad_cross += 1
    canon = next(iter(fins))
    reps = [s for s in sids if s == lab]
    rows.append({
        "rd65_unit_id": canon,
        "rd65_unit_alias": lab,
        "representative_accession": reps[0] if reps else "",
        "member_n_in_formal13": len(sids),
        "member_n_in_final_D2": sum(1 for s in sids if s in seq_fin),
        "excluded_member_n": sum(1 for s in sids if s in exc),
        "calibration_rows": sum(1 for s in sids if s in calib),
    })
rows.sort(key=lambda x: x['rd65_unit_id'])
with open(f"{OUT}/01_RdRp65_unit_crosswalk.tsv", 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter='\t')
    w.writeheader()
    w.writerows(rows)

# ---- OL472300.1 genus-level calibration labels ----
o = calib['OL472300.1']
upd = [
    ("r1_formal_genus_label", o['r1_formal_genus_label'], "",
     "sequence-table genus cleared (ICTV_MSL41 genus status withdrawn); genus-level label no longer valid"),
    ("label_agreement", o['label_agreement'], "ONE_MISSING",
     "original label Ourmiavirus / formal label empty → ONE_MISSING（same enumeration as the existing 39 rows)"),
    ("vc80_final_id", o['vc80_final_id'], "awaiting new VC80 cluster backfill (currently old mapping, STALE)",
     "after new clustering, backfill_vc80.py write"),
    ("rd65_unit", o['rd65_unit'], o['rd65_unit'], "RdRp65 unit IDs unchanged (no re-clustering)"),
    ("threshold_evaluation", "counted at genus level under Ourmiavirus", "no longer counted at genus level (family-level anchor Botourmiaviridae)",
     "re-ran 14 threshold evaluations; core truth members 23046→23045，selected threshold remains 65%"),
]
with open(f"{OUT}/02_OL472300_genus_label_update.tsv", 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(["field", "before", "after", "note"])
    for row in upd:
        w.writerow(row)

# ---- QC ----
fin_members = sum(1 for r in seq_fin.values() if r['rdrp_operational_cluster_id'].strip())
qc = [
    ("units_canonical", len(rows), 1615, len(rows) == 1615),
    ("members_in_formal13", sum(r['member_n_in_formal13'] for r in rows), 27409,
     sum(r['member_n_in_formal13'] for r in rows) == 27409),
    ("members_in_final_D2", sum(r['member_n_in_final_D2'] for r in rows), fin_members,
     sum(r['member_n_in_final_D2'] for r in rows) == fin_members),
    ("excluded_members_with_rdrp", sum(r['excluded_member_n'] for r in rows), 0,
     sum(r['excluded_member_n'] for r in rows) == 0),
    ("units_mapping_to_multiple_canonical", bad_cross, 0, bad_cross == 0),
    ("calibration_rows", sum(r['calibration_rows'] for r in rows), 27409,
     sum(r['calibration_rows'] for r in rows) == 27409),
]
with open(f"{OUT}/03_RdRp65_mapping_QC.tsv", 'w') as f:
    f.write("check\tvalue\texpected\tpass\n")
    for n, v, e, ok in qc:
        f.write(f"{n}\t{v}\t{e}\t{'True' if ok else 'False'}\n")
for n, v, e, ok in qc:
    print(f"{'PASS' if ok else 'FAIL'}\t{n}\t{v}\t{e}")
print("units", len(rows), "fin_members", fin_members)
