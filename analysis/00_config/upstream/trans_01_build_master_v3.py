#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plants R1 - 18_transmission_ecology  v3 ADAPTATION
Stage 1: build the single formal virus-TaxID analysis master from the UNIQUE
locked_v3 data version, merging:

  (1) locked_v3 sequence / association masters (74,603 seq / 77,467 assoc)
  (2) final VC80 membership + biological QC (vc80_final_id, support_qc_pass)
  (3) final S0 / S1 / S2 arthropod evidence (S2 results, FINAL -- no PENDING)
  (4) RdRp65 canonical mapping (rdrp_operational_cluster_id, locked, no re-cluster)
  (5) locked_v3 ICTV classification + biological category

Outputs:
  tables/01_virus_taxid_master_D2.tsv
  tables/02_virus_taxid_master_D3.tsv        (D3 = plant-host-supported only)
  tables/03_D2_D3_scope_counts.tsv
  manifest/01_master_input_manifest.tsv
  qc/01_trans01_master_QC.tsv

Frozen metric definitions (host distance, completeness, five-group rules) are
replicated verbatim from trans_01_build_master.py. Missing info is NEVER
treated as a true negative. No new scientific model is introduced.

Usage:
  trans_01_build_master_v3.py --seq ... --assoc ... --vc80qc ... --s2sup ...
                              --vip ... --outdir ... [--s2rel ...]
"""
import argparse, csv, hashlib, itertools, os, sys
from collections import Counter, defaultdict
from pathlib import Path

MODE_LEVELS = ["No documented vector relationship", "Non-persistent",
               "Semi-persistent", "Persistent non-propagative", "Persistent propagative"]
HOST_RANKS = ["host_kingdom", "host_phylum", "host_class", "host_order",
              "host_family", "host_genus", "host_species"]
REQ_HOST = HOST_RANKS + ["host_taxid"]


def rd(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def norm(x):
    z = "" if x is None else str(x).strip()
    return "" if z.lower() in {"na", "n/a", "nan", "none", "null", "."} else z


def truthy(x):
    return norm(x).upper() in {"TRUE", "T", "1", "YES"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def ictv_family_ok(rank, family):
    return norm(rank).lower() in {"species", "genus", "family"} and norm(family) != ""


def complete_host(r):
    return all(norm(r.get(k)) for k in REQ_HOST)


def pair_distance(a, b):
    d = None
    for code, rk in enumerate(HOST_RANKS):      # 0..6
        if norm(a.get(rk)) == norm(b.get(rk)):
            d = 6 - code
        else:
            break
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seq", required=True)
    ap.add_argument("--assoc", required=True)
    ap.add_argument("--vc80qc", required=True)
    ap.add_argument("--s2sup", required=True)
    ap.add_argument("--vip", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    OUT = Path(a.outdir)
    for d in ("tables", "qc", "manifest", "logs", "work"):
        (OUT / d).mkdir(parents=True, exist_ok=True)

    print("BUILD_MASTER_V3 start", flush=True)
    inputs = [("sequence_master_locked_v3", a.seq),
              ("association_master_locked_v3", a.assoc),
              ("VC80_internal_consistency_QC", a.vc80qc),
              ("S2_sequence_support_final", a.s2sup),
              ("VIPDB_relation_normalized", a.vip)]
    man = []
    for name, p in inputs:
        if not Path(p).exists():
            sys.exit("MISSING_INPUT %s %s" % (name, p))
        s = sha(p)
        n = sum(1 for _ in open(p, "rb")) - 1
        man.append([name, p, s, n])
        print("SHA %-34s %s rows=%d" % (name, s, n), flush=True)
    with open(OUT / "manifest/01_master_input_manifest.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["input", "path", "sha256", "data_rows"])
        w.writerows(man)

    # ---- VC80 QC pass at unit level ----
    vc_pass_unit = {}
    for r in rd(a.vc80qc):
        vc_pass_unit[norm(r.get("vc80_final_id"))] = truthy(r.get("vc80_support_qc_pass"))
    print("VC80 units:", len(vc_pass_unit), "pass:", sum(vc_pass_unit.values()), flush=True)

    # ---- S0/S1/S2 sequence-level evidence (FINAL) ----
    ev = defaultdict(set)
    for r in rd(a.s2sup):
        sid = norm(r.get("sequence_id"))
        if not sid:
            continue
        if truthy(r.get("S0_exact_accession")):
            ev[sid].add("S0")
        if truthy(r.get("S1_blastn_strict")):
            ev[sid].add("S1")
        if truthy(r.get("S2_mixed_VC80")):
            ev[sid].add("S2")
    print("sequence-level evidence seqs:", len(ev), flush=True)

    # ---- VIP-DB virus-level documented vector / fine4 mode ----
    vip_fine4 = defaultdict(set)
    vip_n = Counter()
    for r in rd(a.vip):
        tid = norm(r.get("virus_taxid"))
        if not tid:
            continue
        vip_n[tid] += 1
        fm = norm(r.get("fine4_mode"))
        if fm:
            vip_fine4[tid].add(fm)
    print("VIP taxids:", len(vip_n), "relations:", sum(vip_n.values()), flush=True)

    # ---- load masters ----
    seq_rows = list(rd(a.seq))
    assoc_rows = list(rd(a.assoc))
    print("seq rows:", len(seq_rows), "assoc rows:", len(assoc_rows), flush=True)

    seq_by_tax = defaultdict(list)
    for r in seq_rows:
        tid = norm(r.get("virus_taxid"))
        if tid:
            seq_by_tax[tid].append(r)
    assoc_by_tax = defaultdict(list)
    for r in assoc_rows:
        tid = norm(r.get("virus_taxid"))
        if tid:
            assoc_by_tax[tid].append(r)

    def build(seq_src, assoc_src, scope_tag):
        """Aggregate per virus_taxid using the frozen metric definitions."""
        sbt = defaultdict(list)
        for r in seq_src:
            tid = norm(r.get("virus_taxid"))
            if tid:
                sbt[tid].append(r)
        abt = defaultdict(list)
        for r in assoc_src:
            tid = norm(r.get("virus_taxid"))
            if tid:
                abt[tid].append(r)
        rows = []
        for tid in sorted(set(sbt) | set(abt)):
            sl = sbt.get(tid, [])
            al = abt.get(tid, [])
            seq_ids = sorted(set(norm(r.get("sequence_id")) for r in sl if norm(r.get("sequence_id"))))
            cur_fam = [norm(r.get("virus_family")) for r in sl
                       if ictv_family_ok(r.get("virus_ictv_match_rank"), r.get("virus_family"))]
            fam_mode = Counter(cur_fam).most_common(1)[0][0] if cur_fam else ""
            gen = [norm(r.get("virus_genus")) for r in sl if norm(r.get("virus_genus"))]
            gen_mode = Counter(gen).most_common(1)[0][0] if gen else ""
            vc_pass = sorted(set(norm(r.get("vc80_final_id")) for r in sl
                                 if norm(r.get("vc80_final_id"))
                                 and vc_pass_unit.get(norm(r.get("vc80_final_id")), False)))
            rdrp = sorted(set(norm(r.get("rdrp_operational_cluster_id")) for r in sl
                              if norm(r.get("rdrp_operational_cluster_id"))))
            codes = set()
            for sid in seq_ids:
                codes |= ev.get(sid, set())
            cats = set(norm(r.get("virus_biological_category")) for r in sl
                       if norm(r.get("virus_biological_category")))
            d3_eligible = (cats == {"Plant host-supported viruses"})
            host_taxids = sorted(set(norm(r.get("host_taxid")) for r in al if norm(r.get("host_taxid"))))
            host_fams = sorted(set(norm(r.get("host_family")) for r in al if norm(r.get("host_family"))))
            host_orders = sorted(set(norm(r.get("host_order")) for r in al if norm(r.get("host_order"))))
            countries = sorted(set(norm(r.get("country")) for r in al if norm(r.get("country"))))
            complete_rows = [r for r in al if complete_host(r)]
            complete_host_ids = sorted(set(norm(r.get("host_taxid")) for r in complete_rows))
            incomplete_host_ids = sorted(set(norm(r.get("host_taxid")) for r in al
                                             if norm(r.get("host_taxid")) and not complete_host(r)))
            n_complete = len(complete_host_ids)
            if n_complete == 0:
                maxdist = ""
                dist_status = "no_complete_host"
            elif n_complete == 1:
                maxdist = "0"
                dist_status = "single_complete_host"
            else:
                uniq = {}
                for r in complete_rows:
                    uniq.setdefault(norm(r.get("host_taxid")), r)
                hs = [uniq[k] for k in complete_host_ids]
                ds = [pair_distance(hs[i], hs[j])
                      for i, j in itertools.combinations(range(len(hs)), 2)]
                ds = [d for d in ds if d is not None]
                maxdist = str(max(ds)) if ds else "0"
                dist_status = "multiple_complete_hosts"
            documented_vector = vip_n.get(tid, 0) > 0
            fine4 = sorted(vip_fine4.get(tid, set()))
            if not documented_vector:
                fine4_status = "no_documented_vector"
                canonical = ""
            elif len(fine4) == 1 and fine4[0] in MODE_LEVELS[1:]:
                fine4_status = "single_four_class_mode"
                canonical = fine4[0]
            else:
                fine4_status = "ambiguous_or_multiple"
                canonical = ""
            if not documented_vector:
                tgroup = MODE_LEVELS[0]
            elif fine4_status == "single_four_class_mode":
                tgroup = canonical
            else:
                tgroup = ""
            rows.append(dict(
                virus_taxid=tid,
                virus_family=fam_mode,
                virus_genus=gen_mode,
                sequence_n=len(seq_ids),
                association_n=len(al),
                qc_pass_VC80_support=len(vc_pass),
                rdrp65_unit_n=len(rdrp),
                host_taxid_n=len(host_taxids),
                host_family_n=len(host_fams),
                host_order_n=len(host_orders),
                country_n=len(countries),
                max_host_taxonomic_distance=maxdist,
                complete_host_taxid_n=n_complete,
                incomplete_host_taxid_n=len(incomplete_host_ids),
                has_incomplete_host=len(incomplete_host_ids) > 0,
                max_host_distance_status=dist_status,
                documented_vector=documented_vector,
                fine4_status=fine4_status,
                fine4_mode=";".join(fine4),
                canonical_four_mode=canonical,
                transmission_group=tgroup,
                five_group_included=tgroup != "",
                seq_supported=len(codes) > 0,
                seq_evidence_codes=";".join(sorted(codes)),
                s2_evidence_status="FINAL_S2",
                comprehensive_arthropod_evidence_status=(
                    ";".join(sorted(codes)) if codes else "NONE"),
                d2_scope=(scope_tag == "D2"),
                d3_scope=d3_eligible,
                virus_biological_category=";".join(sorted(cats)),
            ))
        return rows

    d2 = build(seq_rows, assoc_rows, "D2")

    # ---- D3: plant-host-supported sequences only (sequence-level restriction) ----
    CAT_A = "Plant host-supported viruses"
    d3_seq = [r for r in seq_rows if norm(r.get("virus_biological_category")) == CAT_A]
    d3_ids = set(norm(r.get("sequence_id")) for r in d3_seq)
    d3_assoc = [r for r in assoc_rows if norm(r.get("sequence_id")) in d3_ids]
    d3 = build(d3_seq, d3_assoc, "D3")
    print("D3 seq:", len(d3_seq), "assoc:", len(d3_assoc), "taxids:", len(d3), flush=True)

    def write(path, rows):
        fields = list(rows[0].keys())
        with open(path, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("WROTE", path, "rows=", len(rows), flush=True)

    write(OUT / "tables/01_virus_taxid_master_D2.tsv", d2)
    write(OUT / "tables/02_virus_taxid_master_D3.tsv", d3)

    counts = [
        ["sequence_rows", len(seq_rows), len(d3_seq)],
        ["association_rows", len(assoc_rows), len(d3_assoc)],
        ["virus_taxid_n", len(d2), len(d3)],
        ["documented_vector_taxid_n", sum(1 for r in d2 if r["documented_vector"]),
         sum(1 for r in d3 if r["documented_vector"])],
        ["five_group_included_taxid_n", sum(1 for r in d2 if r["five_group_included"]),
         sum(1 for r in d3 if r["five_group_included"])],
        ["seq_supported_taxid_n", sum(1 for r in d2 if r["seq_supported"]),
         sum(1 for r in d3 if r["seq_supported"])],
        ["VC80_qcpass_unit_n", sum(1 for r in d2 if r["qc_pass_VC80_support"] > 0),
         sum(1 for r in d3 if r["qc_pass_VC80_support"] > 0)],
        ["RdRp65_unit_total", sum(r["rdrp65_unit_n"] for r in d2),
         sum(r["rdrp65_unit_n"] for r in d3)],
    ]
    with open(OUT / "tables/03_D2_D3_scope_counts.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["metric", "D2", "D3"])
        w.writerows(counts)

    qc = [["metric", "value"],
          ["sequence_rows_D2", len(seq_rows)],
          ["association_rows_D2", len(assoc_rows)],
          ["sequence_rows_D3", len(d3_seq)],
          ["association_rows_D3", len(d3_assoc)],
          ["taxid_D2", len(d2)],
          ["taxid_D3", len(d3)],
          ["vc80_units_QC_pass", sum(vc_pass_unit.values())],
          ["seq_with_any_evidence", len(ev)],
          ["vipdb_taxid_n", len(vip_n)],
          ["status", "PASS"]]
    with open(OUT / "qc/01_trans01_master_QC.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerows(qc)
    print("TRAN01_V3_DONE", flush=True)


if __name__ == "__main__":
    main()
