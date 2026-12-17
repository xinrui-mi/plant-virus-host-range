#!/usr/bin/env python3
"""Figure 1 v4 -- read-only acceptance checks on outputs."""
import re
from pathlib import Path

ROOT = Path("PLANTS_R1_ROOT/outputs/Figure1_v4")
FIG = ROOT / "figures"
ok = True

def chk(name, cond, detail=""):
    global ok
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")
    if not cond:
        ok = False

svg = (FIG / "Figure1_v4.svg").read_text()

# 1) one font family, two sizes
fams = set(re.findall(r'font-family:\s*"([^"]+)"', svg))
chk("single font family", fams == {"Helvetica"}, f"-> {sorted(fams)}")
sizes = sorted({float(x) for x in re.findall(r'font-size:\s*([0-9.]+)px', svg)})
chk("two-size typography", sizes == [6.8, 8.2], f"-> {sizes}")

# 2) no panel letters
texts = re.findall(r'<text[^>]*>(.*?)</text>', svg, re.S)
plain = [re.sub(r'<[^>]+>', '', t).strip() for t in texts]
chk("no a-f panel letters", not any(re.fullmatch(r'[a-fA-F]', t) for t in plain))

# 3) all panels + composite exports
for p in "abcdef":
    fp = FIG / f"Figure1{p}_v4_preview.png"
    chk(f"panel {p} preview", fp.exists() and fp.stat().st_size > 10000)
for name in ["Figure1_v4.pdf", "Figure1_v4.svg", "Figure1_v4_preview.png"]:
    fp = FIG / name
    chk(f"composite {name}", fp.exists() and fp.stat().st_size > 10000)

# 4) f panel: plain titles present, NO strip background (no grey box rect behind titles)
fsvg = (FIG / "Figure1f_v4.svg").read_text()
for t in ["Virus family", "Host family", "Country"]:
    chk(f"f plain title: {t}", f">{t}<" in fsvg)
chk("f has no facet strip background", "strip" not in fsvg.lower())

# 5) Venn numbers (retained-sequence overlap) and headline numbers present in panel a svg
asvg = (FIG / "Figure1a_v4.svg").read_text()
for v in ["69,017", "2,227", "843", "2,516", "74,603", "77,467", "11,207"]:
    chk(f"panel a number {v}", v in asvg)

# 6) source segments present in panel a
for t in ["Data sources", "Harmonization & curation",
          "Accession overlap in retained sequences", "Final dataset"]:
    chk(f"panel a heading: {t}", t in asvg or t.replace("&", "&amp;") in asvg)

print("=== OVERALL ===", "PASS" if ok else "FAIL")
raise SystemExit(0 if ok else 1)
