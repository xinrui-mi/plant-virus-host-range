#!/usr/bin/env python3
"""VC80 post-clustering integrity / biological-identity checks (R1_final_v3).

check items（any failure → exit code 1):
  1. clstr total member count == input FASTA sequence count
  2. clstr member sequence_id set == input FASTA ID set (no redundancy, no omission)
  3. no member assigned to multiple clusters
  4. exactly one representative per cluster (clstr line ending '*'）
  5. representative FASTA ID set == clstr representative set
  6. each representative's sequence content is identical to the same-ID sequence in the input FASTA (per-sequence sha256 comparison)
  7. cluster count == representative count
Usage: validate_vc80.py <clstr> <input.fasta> <rep.fasta> <out_qc.tsv>
"""
import sys, hashlib, re
from collections import defaultdict

clstr, in_fa, rep_fa, out_qc = sys.argv[1:5]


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


# ---- clstr parsing: follows the original 07-script rules ('>' to the first '...' as sequence_id) ----
clusters = defaultdict(list)
cur = None
with open(clstr, errors='replace') as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('>Cluster'):
            cur = int(line.split()[1])
            continue
        if not line.strip():
            continue
        m = re.search(r'>(.+?)\.\.\.', line)
        if not m:
            raise SystemExit(f'clstr line could not be parsed: {line}')
        clusters[cur].append((m.group(1), line.rstrip().endswith('*')))

members = [sid for v in clusters.values() for sid, _ in v]
member_set = set(members)
in_seqs = read_fasta(in_fa)
rep_seqs = read_fasta(rep_fa)

cluster_ids = sorted(clusters)
reps = {}
multi_rep = [c for c, v in clusters.items() if sum(1 for _, r in v if r) != 1]
for c, v in clusters.items():
    for sid, isrep in v:
        if isrep:
            reps.setdefault(c, []).append(sid)

rep_set = {s for v in reps.values() for s in v}
in_ids = set(in_seqs)
rep_fa_ids = set(rep_seqs)

# representative sequence content consistency
rep_content_bad = [s for s in (rep_set & rep_fa_ids)
                   if sha(rep_seqs[s]) != sha(in_seqs.get(s, ''))]
rep_missing_in_in = sorted(rep_set - in_ids)
rep_missing_in_repfa = sorted(rep_set - rep_fa_ids)

checks = [
    ('clstr_member_total', len(members), len(in_ids), len(members) == len(in_ids)),
    ('clstr_members_equal_fasta_ids', len(member_set), len(in_ids), member_set == in_ids),
    ('clstr_missing_from_fasta', len(sorted(in_ids - member_set)), 0, not (in_ids - member_set)),
    ('clstr_extra_not_in_fasta', len(sorted(member_set - in_ids)), 0, not (member_set - in_ids)),
    ('duplicate_member_assignments', len(members) - len(member_set), 0, len(members) == len(member_set)),
    ('clusters', len(cluster_ids), len(cluster_ids), True),
    ('clusters_without_exactly_one_rep', len(multi_rep), 0, not multi_rep),
    ('representatives', len(rep_set), len(cluster_ids), len(rep_set) == len(cluster_ids)),
    ('rep_ids_equal_rep_fasta_ids', len(rep_set & rep_fa_ids), len(rep_set), rep_set == rep_fa_ids),
    ('rep_missing_in_input_fasta', len(rep_missing_in_in), 0, not rep_missing_in_in),
    ('rep_missing_in_rep_fasta', len(rep_missing_in_repfa), 0, not rep_missing_in_repfa),
    ('rep_sequence_content_mismatch', len(rep_content_bad), 0, not rep_content_bad),
]

with open(out_qc, 'w') as o:
    o.write('check\tvalue\texpected\tpass\n')
    for name, val, exp, ok in checks:
        o.write(f'{name}\t{val}\t{exp}\t{"True" if ok else "False"}\n')

bad = [c[0] for c in checks if not c[3]]
for name, val, exp, ok in checks:
    print(f'{"PASS" if ok else "FAIL"}\t{name}\t{val}\t{exp}')
if bad:
    print('VC80_VALIDATION_FAILED: ' + ','.join(bad))
    if multi_rep:
        print('  clusters_without_exactly_one_rep (first 5):', multi_rep[:5])
    if rep_content_bad:
        print('  rep_sequence_content_mismatch (first 5):', rep_content_bad[:5])
    sys.exit(1)
print('VC80_VALIDATION_PASS')
