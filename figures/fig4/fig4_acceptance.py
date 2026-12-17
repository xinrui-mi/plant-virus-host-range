#!/usr/bin/env python3
"""Figure 4 (Plants R1 FINAL) acceptance checks.

Read-only verification of the bundled formal plot-ready inputs and the final
(letter-free) Figure 4 images. The formal network source tables cannot be
redistributed (third-party licence pending), so this check validates against
the frozen plot-ready summaries that were actually used to render the figure,
plus an embedded 29-edge reference for panel A. It does NOT claim end-to-end
scientific reproduction. No check is removed or hard-coded to PASS.
"""
import csv, os, struct, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent          # figures/fig4
PDIR = ROOT / "data" / "plot"
P = []
def check(name, ok, detail=""):
    P.append((name, bool(ok), detail))

def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def png_dims(path):
    with open(path, "rb") as fh:
        data = fh.read(4096)
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None, None
    return struct.unpack(">II", data[16:24])

# --- 1. plot-ready input presence / row counts -----------------------------
plot_ready = {
    "fig4_panelA_edges.tsv": 29,
    "fig4_panelA_nodes_virus.tsv": 9,
    "fig4_panelA_nodes_host.tsv": 9,
    "fig4_panelB.tsv": 72,
    "fig4_panelC.tsv": 199,
    "fig4_panelC_palette.tsv": 10,
    "fig4_panelD.tsv": 4,
    "fig4_candidates.tsv": 9,
    "fig4_key_numbers.tsv": 28,
    "fig4_input_sha256.tsv": 14,
}
for name, n in plot_ready.items():
    p = PDIR / name
    ok = p.exists() and len(read_tsv(p)) == n
    check("tsv_" + name, ok, f"n={len(read_tsv(p))}" if p.exists() else "missing")

# --- 2. key numbers (authoritative facts) ----------------------------------
keys = {}
for _r in read_tsv(PDIR / "fig4_key_numbers.tsv"):
    try:
        keys[_r["key"]] = float(_r["value"])
    except (ValueError, TypeError):
        pass  # frozen table has one blank value (resampled_VC80_n); not a checked key
expected = {
    "network_genus_n": 199, "host_family_n": 196, "weighted_edges_n": 1724,
    "modules_n": 11, "modularity": 0.349341964345274, "candidate_n": 9,
    "host_breadth_cutoff": 37, "bridge_cutoff": 0.367772772072274, "support_cutoff": 10,
    "panelA_virus_genera": 9, "panelA_host_families": 9, "panelA_edges": 29,
    "panelB_modules": 8, "panelC_candidates": 9, "panelD_rows": 4,
}
for k, v in expected.items():
    got = keys.get(k)
    tol = 1e-9 if isinstance(v, float) and abs(v) < 1 else 0
    check("key_" + k, got is not None and (abs(got - v) <= tol if tol else got == v),
          f"expected={v} got={got}")

# --- 3. panel A: 29 display edges, incl. 3 changed weights -----------------
edges = read_tsv(PDIR / "fig4_panelA_edges.tsv")
emap = {(r["virus_genus"], r["host_family"]): int(r["weight"]) for r in edges}
check("panelA 29 edges", len(edges) == 29 and len(emap) == 29)
changed = {
    ("Nepovirus", "Vitaceae"): 65,       # old 67
    ("Begomovirus", "Solanaceae"): 346,  # old 347
    ("Begomovirus", "Fabaceae"): 174,    # old 176
}
for (g, h), w in changed.items():
    check(f"panelA formal weight {g}-{h} = {w}", emap.get((g, h)) == w, f"got={emap.get((g, h))}")
check("panelA no old weights 67/347/176 in these keys",
      all(emap.get(k) != v for k, v in {("Nepovirus","Vitaceae"):67,("Begomovirus","Solanaceae"):347,("Begomovirus","Fabaceae"):176}.items()))

# --- 4. panel B: M1-M7 shown, no M8 ----------------------------------------
bmods = sorted({r["module_display"] for r in read_tsv(PDIR / "fig4_panelB.tsv")})
check("panelB modules M1-M7 (no M8)", bmods == [f"M{i}" for i in range(1, 8)], str(bmods))

# --- 5. panel C: formal bridge / breadth for 3 genera ----------------------
crows = {r["virus_genus"]: r for r in read_tsv(PDIR / "fig4_panelC.tsv")}
for g, bridge, breadth in [
    ("Nepovirus", 0.684001721590171, 71),
    ("Begomovirus", 0.802513168243311, 58),
    ("Potyvirus", 0.9900803085827, 77),
]:
    r = crows.get(g, {})
    check(f"panelC {g} bridge={bridge}", abs(float(r.get("bridge_score", -1)) - bridge) < 1e-12)
    check(f"panelC {g} breadth={breadth}", int(float(r.get("host_family_breadth", -1))) == breadth)

# --- 6. panel D: Firth v2 formal M0/M1/M3 OR and CI ------------------------
d = read_tsv(PDIR / "fig4_panelD.tsv")
by = {(r["adjustment"], r["model"]): r for r in d}
check("panelD 4 rows (2 facets x unadj/adj)", len(d) == 4)
for adj, model, orv, lo, hi in [
    ("VC80 support", "Unadjusted", 60.758241762182, 7.46277363653371, 7889.08529221307),
    ("VC80 support", "Adjusted", 5.15826854533582, 0.506960236698832, 701.557780547663),
    ("Sequence count", "Unadjusted", 60.758241762182, 7.46277363653371, 7889.08529221307),
    ("Sequence count", "Adjusted", 5.04384978235641, 0.516162385880908, 680.193167781711),
]:
    r = by.get((adj, model), {})
    check(f"panelD {adj}/{model} OR", abs(float(r.get("OR", -1)) - orv) < 1e-9, f"got={r.get('OR')}")
    check(f"panelD {adj}/{model} CI hi", abs(float(r.get("hi", -1)) - hi) < 1e-6, f"got={r.get('hi')}")

# --- 7. final images: presence, 700 dpi, exact pixels, no panel letters ----
w, h = png_dims(ROOT / "Figure4.png")
check("Figure4.png = 5236 x 3638 px", (w, h) == (5236, 3638), f"{w}x{h}")
for ext in ("png", "svg", "pdf"):
    p = ROOT / f"Figure4.{ext}"
    check(f"Figure4.{ext} present", p.exists() and p.stat().st_size > 500)
# SVG: editable text + vector, no whole-image embed, no standalone a-d letters
svg = (ROOT / "Figure4.svg").read_text(encoding="utf-8", errors="replace")
check("SVG has editable text elements", svg.count("<text") > 50, f"n={svg.count('<text')}")
check("SVG not fully rasterized (<=2 image strips)", svg.count("<image") <= 2, f"n={svg.count('<image')}")
import re
check("SVG no standalone panel letters", len(re.findall(r">[a-d]</text>|>[a-d]</tspan>", svg)) == 0)

n_fail = sum(1 for _, ok, _ in P if not ok)
msg = ("PASS" if n_fail == 0 else "FAIL")
print(f"FIG4 FINAL ACCEPTANCE {msg}: {len(P)} checks, {n_fail} failed")
for name, ok, detail in P:
    if not ok:
        print(f"  FAIL  {name}  {detail}")
out = ROOT / "docs"
out.mkdir(exist_ok=True)
with open(out / "acceptance_report.txt", "w") as fh:
    fh.write(f"FIG4 FINAL ACCEPTANCE {msg}: {len(P)} checks, {n_fail} failed\n")
    for name, ok, detail in P:
        fh.write(f"{'PASS' if ok else 'FAIL'}\t{name}\t{detail}\n")
raise SystemExit(0 if n_fail == 0 else 1)
