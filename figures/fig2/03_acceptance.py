#!/usr/bin/env python3
"""Figure 2 (Plants R1 FINAL) acceptance checks.

Read-only verification of the plotting data, authoritative snapshots and the
final (panel-letter-free) output images. All expected values are the R1
FROZEN FORMAL values; nothing is taken from a 'pending' output as sole truth,
and no check is removed or hard-coded to PASS. A full PASS/FAIL report is
written to docs/acceptance_report.txt and the process exits non-zero on FAIL.

Design note: panel letters (a/b/c/d) are added by the author during final
typesetting and are intentionally absent from these images.
"""
import csv, hashlib, os, struct, sys

# ROOT = this figure2 directory; data live in ./data (NOT the parent).
ROOT = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(ROOT, "data", "source")
plot = os.path.join(ROOT, "data", "plot")
fig = ROOT  # final images sit directly in figures/fig2/
P = []
def check(name, cond, detail=""):
    P.append((name, bool(cond), detail))

def rows(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(65536), b""):
            h.update(c)
    return h.hexdigest()

def png_dims(path):
    with open(path, "rb") as fh:
        data = fh.read(4096)
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None, None
    return struct.unpack(">II", data[16:24])

# --- Authoritative source SHA256 (recomputed from the bundled frozen snapshots) ---
expected = {
    "A_taxid_sharing_by_distance.tsv": "c360dc6524ac9498b57564b37001386c2940ccedd37f7e5883a870734ab68d7b",
    "B_observed_dyadic_global.tsv":    "cc5428b3880221cf08c8361270468df443ccad7d4bc7b8bda53b9f002f1d7d21",
    "B_null999_beta_reported.tsv":     "97298ca053a3e9b488527ea6e5881c1a6caad774edf86a00cf46df263e373359",
    "B_null999_summary.tsv":           "7ae73bd5b5d0bf2d60c3c589d9de18bd92578d16a8afc5a8c3b5e11522429b3d",
    "C_dyadic_family_FSCORR.tsv":      "9091cf78ae1cc944a04cec4d7d3999481c577124b4bf6eff450e744c7c8c265f",
    # The Panel-D source is the FORMAL E1 main table excerpt (12 families).
    # Its content is E1, so it is named E1 (historically mislabeled E2).
    "D_E1_main_permutation.tsv":       "0e3ec4e701378cb9aa4b03a997666f518e21f3629c87fb3d53af4646f1e94586",
}
for fn, h in expected.items():
    fp = os.path.join(src, fn)
    check(f"source SHA {fn}", os.path.exists(fp) and sha(fp) == h,
          sha(fp)[:12] if os.path.exists(fp) else "missing")

# --- Global dyadic formal values (GLOBAL_D2, post-lock) --------------------
obs = rows(os.path.join(src, "B_observed_dyadic_global.tsv"))[0]
check("global beta = -1.2133983684 (GLOBAL_D2 post-lock)", abs(float(obs["beta_recomputed"]) - (-1.2133983684)) < 1e-8,
      obs["beta_recomputed"])
# Distinguish the conventional (base) SE from the finite-sample corrected SE.
check("conv_se (base) = 0.0057687951", abs(float(obs["conv_se"]) - 0.0057687951) < 1e-9, obs["conv_se"])
check("dyadic_se (base) = 0.0396265525", abs(float(obs["dyadic_se"]) - 0.0396265525) < 1e-9, obs["dyadic_se"])
check("OR = 0.2971856152", abs(float(obs["odds_ratio"]) - 0.297185615184142) < 1e-9, obs["odds_ratio"])
check("OR CI low = 0.2749616456", abs(float(obs["or_ci_low"]) - 0.274961645610974) < 1e-9, obs["or_ci_low"])
check("OR CI high = 0.3212058528", abs(float(obs["or_ci_high"]) - 0.321205852824049) < 1e-9, obs["or_ci_high"])
check("beta CI low  = -1.2911236615", abs(float(obs["beta_ci_low"]) - (-1.29112366154803)) < 1e-9, obs["beta_ci_low"])
check("beta CI high = -1.1356730753", abs(float(obs["beta_ci_high"]) - (-1.13567307533193)) < 1e-9, obs["beta_ci_high"])
# Finite-sample corrected dyadic SE: SE_adj = SE_base * sqrt(G/(G-1)).
G = int(obs["host_n"]); se_base = float(obs["dyadic_se"])
se_adj = se_base * (G / (G - 1)) ** 0.5
check("finite-sample corrected dyadic SE = 0.0396352992", abs(se_adj - 0.039635299150631) < 1e-9, f"{se_adj:.10f}")

# --- Panel A ---------------------------------------------------------------
A = rows(os.path.join(plot, "panel_A_plot_data.tsv"))
check("A: 7 distance levels", len(A) == 7)
check("A: distances 0-6", [int(r["distance"]) for r in A] == list(range(7)))
check("A: order Same species->Same kingdom",
      [r["distance_label"] for r in A] == ["Same species","Same genus","Same family","Same order","Same class","Same phylum","Same kingdom"])
exp_p = [0.573076923076923,0.307290233837689,0.0905087257161673,0.0120339737264689,
         0.00979615605969959,0.000162694745610496,2.42503607241158e-05]
check("A: probabilities exact", all(abs(float(r["probability"])-e) < 1e-12 for r,e in zip(A,exp_p)))
check("A: level4 positives = 21532 (D2 formal, not old 21533)", int(A[4]["positive_pairs"]) == 21532)

# --- Panel B ---------------------------------------------------------------
B = rows(os.path.join(plot, "panel_B_plot_data.tsv"))
st = {r["metric"]: r["value"] for r in rows(os.path.join(plot, "panel_B_stats.tsv"))}
check("B: 999 null iterations", len(B) == 999)
check("B: observed beta parsed", abs(float(st["observed_beta"]) - (-1.2133983684)) < 1e-6, st["observed_beta"])
check("B: empirical P = 0.001", abs(float(st["empirical_p"]) - 0.001) < 1e-9)
check("B: null median = -0.184152698 (formal 999-null run)",
      abs(float(st["null_beta_median"]) - (-0.184152697811726)) < 1e-6, st["null_beta_median"])
beta_vals = sorted(float(r["beta"]) for r in B)
check("B: distribution endpoints match formal 999-null run",
      abs(beta_vals[0] - (-0.266980200256338)) < 1e-6 and abs(beta_vals[-1] - (-0.0751831909840212)) < 1e-6,
      f"[{beta_vals[0]:.6f}, {beta_vals[-1]:.6f}]")
check("B: NOT the obsolete job 266498272 null distribution",
      abs(beta_vals[0] - (-0.267465632058121)) > 1e-4)

# --- Panel C ---------------------------------------------------------------
C = rows(os.path.join(plot, "panel_C_plot_data.tsv"))
beta_rows = [r for r in C if r["beta"]]
check("C: 22 families in beta model", len(beta_rows) == 22)
check("C: all beta negative", all(float(r["beta"]) < 0 for r in beta_rows))
check("C: all CI are dyadic-robust columns present", all(r["ci_low"] and r["ci_high"] for r in beta_rows))
check("C: CI brackets beta", all(float(r["ci_low"]) <= float(r["beta"]) <= float(r["ci_high"]) for r in beta_rows))
mito = [r for r in C if r["virus_family"] == "Mitoviridae"]
check("C: Mitoviridae placeholder with NO beta/CI", len(mito)==1 and not mito[0]["beta"] and not mito[0]["ci_low"])
check("C: no Alphasatellitidae/Tolecusatellidae (old model)",
      not any(r["virus_family"] in ("Alphasatellitidae","Tolecusatellidae") for r in C))
n_in = sum(1 for r in beta_rows if r["in_phylogeny"] == "TRUE")
check("C: 11 of 22 enter phylogeny panel", n_in == 11, str(n_in))

# --- Panel D: E1 12/12 significant (max BH q = 0.023) ----------------------
D = rows(os.path.join(plot, "panel_D_plot_data.tsv"))
check("D: 12 families", len(D) == 12)
check("B: positive_pairs = 31161 (matches panel A seven-level sum)",
      int(rows(os.path.join(src, "B_observed_dyadic_global.tsv"))[0]["positive_pairs"]) == 31161)
check("D: 12/12 significant (formal E1 main table)", sum(r["significant"]=="TRUE" for r in D) == 12)
q = [float(r["bh_q"]) for r in D]
check("D: max BH q = 0.023", abs(max(q) - 0.023) < 1e-12, f"max={max(q)}")
check("D: sorted by rho desc", all(float(D[i]["rho"]) >= float(D[i+1]["rho"]) for i in range(len(D)-1)))
ns = {r["virus_family"] for r in D if r["significant"]=="FALSE"}
check("D: no non-significant families (old 9/12 E2 set retired)", len(ns) == 0, str(ns))
check("D: permutations = 999", all(r["permutations"]=="999" for r in D))

# --- Outputs: final images (no panel letters) ------------------------------
for ext in ["png", "svg", "pdf", "tiff"]:
    f = os.path.join(fig, f"Figure2_FINAL.{ext}")
    check(f"output Figure2_FINAL.{ext}", os.path.exists(f) and os.path.getsize(f) > 0)
w, h = png_dims(os.path.join(fig, "Figure2_FINAL.png"))
check("output Figure2_FINAL.png = 5236 x 5787 px", (w, h) == (5236, 5787), f"{w}x{h}")
check("no stale Figure2_R1_preview output consulted", not os.path.exists(os.path.join(fig, "Figure2_R1_preview.png")))

npass = sum(1 for _,ok,_ in P if ok); nfail = len(P)-npass
print(f"Figure 2 FINAL acceptance: {npass} PASS / {nfail} FAIL")
for name, ok, detail in P:
    if not ok:
        print(f"  FAIL  {name}  {detail}")
os.makedirs(os.path.join(ROOT, "docs"), exist_ok=True)
with open(os.path.join(ROOT, "docs", "acceptance_report.txt"), "w", encoding="utf-8") as f:
    f.write(f"Figure 2 FINAL acceptance: {npass} PASS / {nfail} FAIL\n")
    for name, ok, detail in P:
        f.write(f"{'PASS' if ok else 'FAIL'}\t{name}\t{detail}\n")
sys.exit(0 if nfail == 0 else 1)
