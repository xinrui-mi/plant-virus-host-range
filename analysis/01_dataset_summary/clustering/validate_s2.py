#!/usr/bin/env python3
"""S2 clustering integrity check (R1_final_v3, plant×arthropod mixed VC80).

strict checks; any failure → exit code 1 (no silent skipping of any clstr line / unknown-prefix member):
  1. clstr every line is parseable and the header must carry PLANT| or ARTH| prefix
  2. clstr total member count == combined.fa sequence count
  3. clstr member ID set == combined.fa ID set (no extras, no omissions)
  4. no member in multiple clusters / no within-cluster duplicates
  5. exactly one representative per cluster (line ending '*'）
  6. representative FASTA ID set == clstr representative set
  7. each representative sequence content matches combined.fa same-ID sequences have identical sha256
  8. PLANT / ARTH member countrespectively equal expected values (74,603 / 46,762）
Usage: validate_s2.py <clstr> <combined.fa> <rep.fa> <out_qc.tsv> [expect_plant] [expect_arth]
"""
import sys, re, hashlib
from collections import defaultdict

clstr, comb_fa, rep_fa, out_qc = sys.argv[1:5]
EXP_P = int(sys.argv[5]) if len(sys.argv) > 5 else 74603
EXP_A = int(sys.argv[6]) if len(sys.argv) > 6 else 46762


def read_fasta(path):
    seqs, sid, buf = {}, None, []
    with open(path, errors='replace') as f:
        for line in f:
            if line.startswith('>'):
                if sid is not None:
                    seqs[sid] = ''.join(buf)
                sid = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if sid is not None:
        seqs[sid] = ''.join(buf)
    return seqs


def sha(s):
    return hashlib.sha256(s.upper().encode()).hexdigest()


bad_lines, bad_prefix = [], []
clusters = defaultdict(list)
cur = None
with open(clstr, errors='replace') as f:
    for i, line in enumerate(f, 1):
        line = line.rstrip('\n')
        if line.startswith('>Cluster'):
            cur = int(line.split()[1])
            continue
        if not line.strip():
            continue
        m = re.search(r'>(.+?)\.\.\.', line)
        if not m:
            bad_lines.append((i, line[:120]))
            continue
        h = m.group(1)
        if not (h.startswith('PLANT|') or h.startswith('ARTH|')):
            bad_prefix.append((i, h[:120]))
            continue
        clusters[cur].append((h, line.rstrip().endswith('*')))

members = [h for v in clusters.values() for h, _ in v]
mset = set(members)
comb = read_fasta(comb_fa)
rep = read_fasta(rep_fa)

reps = {}
multi_rep = []
for cid, lst in clusters.items():
    r = [h for h, isr in lst if isr]
    if len(r) != 1:
        multi_rep.append((cid, len(r)))
    else:
        reps[cid] = r[0]

dup_members = len(members) - len(mset)
plant_n = sum(1 for h in members if h.startswith('PLANT|'))
arth_n = sum(1 for h in members if h.startswith('ARTH|'))
rep_mismatch_seq = [h for h in reps.values() if h in comb and sha(comb[h]) != sha(rep.get(h, ''))]

checks = [
    ("clstr_unparsable_lines", len(bad_lines), 0, len(bad_lines) == 0),
    ("clstr_unknown_prefix_members", len(bad_prefix), 0, len(bad_prefix) == 0),
    ("clstr_members", len(members), len(comb), len(members) == len(comb)),
    ("clstr_member_ids_equal_combined", len(mset.symmetric_difference(set(comb))), 0, mset == set(comb)),
    ("duplicate_member_occurrences", dup_members, 0, dup_members == 0),
    ("clusters", len(clusters), len(reps), len(clusters) == len(reps)),
    ("clusters_without_exactly_one_rep", len(multi_rep), 0, len(multi_rep) == 0),
    ("rep_ids_equal_clstr_reps", len(set(rep) ^ set(reps.values())), 0, set(rep) == set(reps.values())),
    ("rep_sequence_sha_mismatch", len(rep_mismatch_seq), 0, len(rep_mismatch_seq) == 0),
    ("plant_members", plant_n, EXP_P, plant_n == EXP_P),
    ("arthropod_members", arth_n, EXP_A, arth_n == EXP_A),
]

with open(out_qc, 'w') as o:
    o.write("check\tvalue\texpected\tpass\n")
    for n, v, e, ok in checks:
        o.write(f"{n}\t{v}\t{e}\t{'True' if ok else 'False'}\n")

ok_all = all(c[3] for c in checks)
for n, v, e, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}\t{n}\t{v}\t{e}")
if bad_lines:
    print("BAD_LINES_SAMPLE", bad_lines[:5])
if bad_prefix:
    print("BAD_PREFIX_SAMPLE", bad_prefix[:5])
print("S2_VALIDATION_PASS" if ok_all else "S2_VALIDATION_FAIL")
sys.exit(0 if ok_all else 1)
