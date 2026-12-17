#!/usr/bin/env python3
"""Read-only verification of Figure3_R1_final inputs and outputs."""
import csv, hashlib
from pathlib import Path

ROOT = Path("PLANTS_R1_ROOT")
OUT = ROOT / "outputs/Figure3_R1_final_20261215"
PDIR = OUT / "data/plot"
FIG = OUT / "figures"
res = []
def check(name, ok, detail=""):
    res.append((name, bool(ok)))
    print(("PASS  " if ok else "FAIL  ") + name + (("  " + detail) if detail else ""))
def tsv(p):
    with open(p, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1<<20), b""): h.update(c)
    return h.hexdigest()

# --- Panel A Venn closure + agreement with authoritative membership table ---
v = {r["set"]: int(r["count"]) for r in tsv(PDIR/"fig3_panelA_venn.tsv")}
check("venn_seq_only_plus_shared_eq_total", v["sequence_only"]+v["shared"]==v["sequence_total"], f'{v["sequence_only"]}+{v["shared"]}={v["sequence_total"]}')
check("venn_vipdb_only_plus_shared_eq_total", v["vipdb_only"]+v["shared"]==v["vipdb_total"], f'{v["vipdb_only"]}+{v["shared"]}={v["vipdb_total"]}')
check("venn_seq_total_319", v["sequence_total"]==319)
check("venn_vipdb_total_408", v["vipdb_total"]==408)

mem = tsv(ROOT/"outputs/20_results_2_4_readonly_audit_20261214/19_final_transmission_closeout_20261214/tables/04B/04_formal_taxid_arthropod_vector_metrics.tsv")
seq = {r["virus_taxid"] for r in mem if r["any_arthropod_sequence_support"]=="TRUE"}
vec = {r["virus_taxid"] for r in mem if r["documented_vector"]=="TRUE"}
check("membership_seq_total_matches", len(seq)==v["sequence_total"], str(len(seq)))
check("membership_vipdb_total_matches", len(vec)==v["vipdb_total"], str(len(vec)))
check("membership_shared_matches", len(seq&vec)==v["shared"], str(len(seq&vec)))
check("membership_seq_only_matches", len(seq-vec)==v["sequence_only"], str(len(seq-vec)))
check("membership_vipdb_only_matches", len(vec-seq)==v["vipdb_only"], str(len(vec-seq)))

# --- Panel B three formal Firth models ---
b = {r["model"]: r for r in tsv(PDIR/"fig3_panelB.tsv")}
check("panelB_three_models", set(b)=={"M0","M1","M2"}, str(sorted(b)))
firth = tsv(ROOT/"outputs/20_results_2_4_readonly_audit_20261214/18_final_acceptance_20261214/07_firth/34_D2_Firth_M0_M1_M2_terms.tsv")
ft = {r["term"]: r for r in firth}
for m in ("M0","M1","M2"):
    row = ft[f"{m}/seq_supported_factor"] if f"{m}/seq_supported_factor" in ft else None
    # build by (model, term) instead
fmap = {(r["model"], r["term"]): r for r in firth}
for m in ("M0","M1","M2"):
    r = fmap[(m,"seq_supported_factor")]
    for key, col in (("odds_ratio","or"),("ci_low","ci_low_exp"),("ci_high","ci_high_exp"),("p_value","p_value_penLRT")):
        got = float(b[m][key]); exp = float(r[col])
        check(f"panelB_{m}_{key}", abs(got-exp)<1e-9, f"got={got} exp={exp}")

# --- Panel D data rows intact + denominators ---
d = tsv(PDIR/"fig3_panelD.tsv")
check("panelD_15_rows", len(d)==15, str(len(d)))
check("panelD_3_outcomes", len({r["outcome_short"] for r in d})==3)
check("panelD_denominators", sorted({r["n"] for r in d if r["n"]!="NA"})==["274","29","31","57"])
mode = tsv(PDIR/"fig3_mode_effects.tsv")
check("panelD_host_order_in_formal", any(r["outcome"]=="Host order breadth" for r in mode))

# --- Output files present ---
for ext in ("png","pdf","tiff","svg"):
    p = FIG/f"Figure3_R1_final.{ext}"
    check(f"output_{ext}_present", p.exists() and p.stat().st_size>1000)

n_ok = sum(1 for _,ok in res if ok)
print(f"\nSUMMARY {n_ok}/{len(res)} PASS")
assert n_ok == len(res), "verification failed"
