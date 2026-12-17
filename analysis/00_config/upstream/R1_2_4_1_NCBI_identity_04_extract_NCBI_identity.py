#!/usr/bin/env python3
"""Extract frozen NCBI identity evidence. No ICTV adoption or exclusions."""
from pathlib import Path
from collections import defaultdict, Counter
import argparse, csv, hashlib, io, json, re, tarfile, tempfile

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT.parent.parent
DUMP = BASE / 'input/19_NCBI_new_taxdump_20260813.tar.gz'
SEQ = ROOT.parent / '1_baseline/input/20_three_source_sequence_master_FINAL.tsv'
INT = ROOT / 'results/integrated_2_3/01_taxid_integrated_evidence.tsv'


def digest(p, algo='sha256'):
    h = hashlib.new(algo)
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''): h.update(b)
    return h.hexdigest()


def read_tsv(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        rd = csv.DictReader(f, delimiter='\t')
        if not rd.fieldnames or len(rd.fieldnames)!=len(set(rd.fieldnames)):
            raise RuntimeError(f'Invalid header: {p}')
        for r in rd:
            if None in r or any(v is None for v in r.values()):
                raise RuntimeError(f'Malformed row in {p}')
            yield r


def dmp_fields(s):
    s=s.rstrip('\r\n')
    if not s.endswith('\t|'):
        raise RuntimeError('Unexpected taxdump delimiter')
    return [x.strip() for x in s[:-2].split('\t|\t')]


def scan(p, handlers):
    # Sequential gzip passes, without unpacking the taxdump or loading all nodes.
    seen=set()
    with tarfile.open(p, 'r|*') as tar:
        for m in tar:
            name=Path(m.name).name
            if name not in handlers or not m.isfile(): continue
            if name in seen: raise RuntimeError(f'Duplicate member {name}')
            seen.add(name)
            print('Reading', name, flush=True)
            with tar.extractfile(m) as f:
                for line in f: handlers[name](dmp_fields(line.decode('utf-8')))
    return seen


def extract(p, wanted):
    merged={}; deleted=set()
    def merge(a):
        if len(a)!=2: raise RuntimeError('Invalid merged.dmp row')
        merged[a[0]]=a[1]
    def delete(a): deleted.add(a[0])
    seen=scan(p, {'merged.dmp':merge,'delnodes.dmp':delete})
    if seen!={'merged.dmp','delnodes.dmp'}:
        raise RuntimeError('Required merged.dmp/delnodes.dmp absent')
    chains={}
    for t in sorted(wanted):
        chain=[t]
        while chain[-1] in merged:
            nxt=merged[chain[-1]]
            if nxt in chain: raise RuntimeError(f'Merge cycle {t}')
            chain.append(nxt)
        chains[t]=chain
    targets={v[-1] for v in chains.values() if v[-1] not in deleted}
    lineage={}
    def lin(a):
        if a[0] in targets:
            lineage[a[0]]=a[1].split() if len(a)>1 else []
    seen=scan(p, {'taxidlineage.dmp':lin})
    if not seen:
        raise RuntimeError('taxidlineage.dmp absent: expected NCBI new_taxdump, do not substitute a different snapshot silently')
    need=targets | {'1'} | {x for v in lineage.values() for x in v}
    nodes={}; names=defaultdict(set)
    def node(a):
        if a[0] in need: nodes[a[0]]=(a[1],a[2])
    def name(a):
        if a[0] in need: names[a[0]].add((a[1],a[2],a[3]))
    seen=scan(p, {'nodes.dmp':node,'names.dmp':name})
    if seen!={'nodes.dmp','names.dmp'}: raise RuntimeError('Required nodes.dmp/names.dmp absent')
    return chains, deleted, nodes, names


def sci(names, t):
    vals=sorted({n for n, u, c in names.get(t,()) if c=='scientific name'})
    return vals[0] if len(vals)==1 else ''


def path_for(t, nodes):
    path=[]; seen=set()
    while t not in seen and t in nodes:
        path.append(t); seen.add(t)
        parent=nodes[t][0]
        if t=='1' and parent=='1': return list(reversed(path)), 'complete'
        if parent==t: break
        t=parent
    return list(reversed(path)), 'incomplete'


def make_evidence(data, wanted, seqs, snapshot_label="synthetic"):
    chains, deleted, nodes, names=data
    identity=[]; aliases=[]; lineage_rows=[]
    for t,r in sorted(wanted.items(),key=lambda x:int(x[0])):
        chain=chains[t]; dest=chain[-1]
        if dest in deleted: status='deleted'
        elif dest not in nodes: status='not_found'
        elif len(chain)>1: status='merged'
        else: status='found'
        resolved=dest if status in {'found','merged'} else ''
        scientific=sci(names,resolved) if resolved else ''
        p,ps=path_for(resolved,nodes) if resolved else ([], 'not_available')
        rankmap=defaultdict(list)
        for pos,n in enumerate(p):
            rank=nodes[n][1]; label=sci(names,n)
            lineage_rows.append({'virus_taxid':t,'resolved_taxid':resolved,'depth':pos,'ancestor_taxid':n,'rank':rank,'scientific_name':label})
            if label: rankmap[rank].append(label)
        name_rows=sorted(names.get(resolved,()))
        for name_taxid in [resolved] + [n for n in p if n != resolved and nodes[n][1] == 'species']:
            if not name_taxid: continue
            for n,u,c in sorted(names.get(name_taxid,())):
                aliases.append({'virus_taxid':t,'resolved_taxid':resolved,'name_taxid':name_taxid,'name_scope':'direct_taxid' if name_taxid==resolved else 'ancestor_species','ncbi_name':n,'ncbi_unique_name':u,'ncbi_name_class':c})
        def rn(rank): return ';'.join(rankmap[rank])
        def compare(old,new):
            if not old or not new: return 'not_comparable'
            return 'same_label' if old.casefold()==new.casefold() else 'different_label'
        identity.append({**r,'ncbi_snapshot':snapshot_label,'ncbi_taxid_status':status,'ncbi_resolved_taxid':resolved,'ncbi_merge_chain':'>'.join(chain),'ncbi_scientific_name':scientific,'ncbi_rank':nodes[resolved][1] if resolved else '', 'ncbi_lineage_status':ps,'ncbi_realm':rn('realm'),'ncbi_kingdom':rn('kingdom'),'ncbi_phylum':rn('phylum'),'ncbi_class':rn('class'),'ncbi_order':rn('order'),'ncbi_family':rn('family'),'ncbi_genus':rn('genus'),'ncbi_species':rn('species'),'ncbi_name_n':len(name_rows),'ncbi_scientific_name_status':'unique' if scientific else 'missing_or_ambiguous','ncbi_family_label_comparison':compare(r['virus_family'],rn('family')),'ncbi_genus_label_comparison':compare(r['virus_genus'],rn('genus')),'sequence_id_n':len(seqs[t]),'accession_like_n':sum(bool(s['accession_base_candidate']) for s in seqs[t]),'identity_verification':'pending','taxonomy_adoption':'not_applied','inclusion_decision':'not_assessed'})
    return identity, aliases, lineage_rows


def write(p, rows, fields=None):
    fields=fields or list(rows[0])
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n'); w.writeheader(); w.writerows(rows)


def self_test():
    def dump(rows): return ''.join('\t|\t'.join(row)+'\t|\n' for row in rows).encode()
    files={
        'merged.dmp':dump([['10','11'],['11','12']]),
        'delnodes.dmp':dump([['20']]),
        'taxidlineage.dmp':dump([['12','1 2'],['30','1 2 12']]),
        'nodes.dmp':dump([['1','1','no rank'],['2','1','family'],['12','2','species'],['30','12','no rank']]),
        'names.dmp':dump([['1','root','','scientific name'],['2','FamilyA','','scientific name'],['12','Virus A','','scientific name'],['12','Old A','','synonym'],['30','Virus B','','scientific name']])}
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'test.tar.gz'
        with tarfile.open(p,'w:gz') as z:
            for n,b in files.items():
                m=tarfile.TarInfo('./'+n);m.size=len(b);z.addfile(m,io.BytesIO(b))
        ids={'10','20','30','99'}
        data=extract(p,ids)
        wanted={t:{'virus_taxid':t,'virus_family':'FamilyA','virus_genus':''} for t in ids}
        identity, aliases, lines=make_evidence(data,wanted,defaultdict(list))
        results={r['virus_taxid']:r for r in identity}
        assert {k:r['ncbi_taxid_status'] for k,r in results.items()}=={'10':'merged','20':'deleted','30':'found','99':'not_found'}
        assert results['10']['ncbi_merge_chain']=='10>11>12'
        assert results['10']['ncbi_family']=='FamilyA' and results['10']['ncbi_lineage_status']=='complete'
        assert any(r['virus_taxid']=='10' and r['ncbi_name']=='Old A' for r in aliases)
        assert len(lines)==7
        assert any(r['virus_taxid']=='30' and r['ncbi_name']=='Old A' and r['name_scope']=='ancestor_species' for r in aliases)
    print('PASS_SYNTHETIC_SELF_TEST')


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--taxdump',type=Path,default=DUMP);ap.add_argument('--sequence',type=Path,default=SEQ);ap.add_argument('--integrated',type=Path,default=INT);ap.add_argument('--out',type=Path,default=ROOT/'results/ncbi_2_4_1');ap.add_argument('--self-test',action='store_true');a=ap.parse_args()
    if a.self_test: self_test();return
    if a.out.exists(): raise RuntimeError(f'Output exists: {a.out}; preserve it and use --out with a new directory')
    for p in [a.taxdump,a.sequence,a.integrated]:
        if not p.is_file(): raise FileNotFoundError(p)
    if digest(a.sequence,'md5')!='1217dfcd8449861f55d37b4943e3088a': raise RuntimeError('Stage20 sequence MD5 mismatch')
    records=list(read_tsv(a.integrated)); wanted={r['virus_taxid']:r for r in records}
    if len(records)!=5979 or len(wanted)!=5979 or not all(t.isdigit() for t in wanted): raise RuntimeError('Integrated TaxID universe mismatch')
    if sum(int(r['sequence_n']) for r in records)!=77512 or sum(int(r['association_n']) for r in records)!=80516: raise RuntimeError('Integrated counts mismatch')
    if any(r['taxonomy_adoption']!='not_applied' or r['inclusion_decision']!='not_assessed' for r in records): raise RuntimeError('Expected unchanged 2.3 input')
    seqs=defaultdict(list); allids=set(); counts=Counter(); accession_rows=[]
    for r in read_tsv(a.sequence):
        sid=r['sequence_id']; t=r['virus_taxid'].strip(); src=r['source_dataset']
        if not sid or sid in allids: raise RuntimeError('Stage20 sequence ID duplicate or missing')
        allids.add(sid);counts[src]+=1
        if src=='Land_Flora_RNA_virome':
            if t.lower() not in {'','na','nan','null'}: raise RuntimeError('Unexpected Land Flora TaxID')
            continue
        if src!='NCBI_VHDB' or t not in wanted: raise RuntimeError(f'Unexpected source/TaxID: {src}/{t}')
        # A syntactic accession candidate, NOT an independently verified accession.
        m=re.fullmatch(r'([A-Z]{1,6}_?[A-Z]{0,6}[0-9]{4,})(?:\.([0-9]+))?',sid)
        s={'virus_taxid':t,'sequence_id':sid,'source_dataset':src,'accession_base_candidate':m.group(1) if m else '', 'accession_version_candidate':(m.group(2) or '') if m else '', 'accession_evidence_status':'sequence_id_syntax_only' if m else 'nonstandard_sequence_id'}
        seqs[t].append(s);accession_rows.append(s)
    if counts!={'NCBI_VHDB':77512,'Land_Flora_RNA_virome':2516} or len(allids)!=80028: raise RuntimeError('Source totals mismatch')
    if set(seqs)!=set(wanted) or any(len(seqs[t])!=int(r['sequence_n']) for t,r in wanted.items()): raise RuntimeError('TaxID sequence counts mismatch')
    data=extract(a.taxdump,set(wanted)); identity, aliases, lines=make_evidence(data,wanted,seqs,a.taxdump.name)
    if len(identity)!=5979 or len(accession_rows)!=77512: raise RuntimeError('Output counts mismatch')
    # Write only after input checks. Refuse to overwrite completed result set.
    out=a.out
    if out.exists(): raise RuntimeError(f'Output exists: {out}; preserve it and use --out with a new directory')
    out.mkdir(parents=True)
    inputs=[{'file':str(p.resolve()),'bytes':p.stat().st_size,'sha256':digest(p)} for p in [a.integrated,a.sequence,a.taxdump]]
    write(out/'00_input_manifest.tsv',inputs)
    write(out/'01_taxid_NCBI_identity.tsv',identity)
    write(out/'02_NCBI_names_long.tsv',aliases,['virus_taxid','resolved_taxid','name_taxid','name_scope','ncbi_name','ncbi_unique_name','ncbi_name_class'])
    write(out/'03_NCBI_lineage_long.tsv',lines,['virus_taxid','resolved_taxid','depth','ancestor_taxid','rank','scientific_name'])
    write(out/'04_taxid_sequence_accession_index.tsv',accession_rows)
    issues=[r for r in identity if r['ncbi_taxid_status']!='found' or r['ncbi_scientific_name_status']!='unique' or r['ncbi_lineage_status']!='complete' or r['ncbi_family_label_comparison']=='different_label' or r['ncbi_genus_label_comparison']=='different_label']
    write(out/'05_identity_review_queue.tsv',issues,list(identity[0]))
    summary=[]
    for field in ['ncbi_taxid_status','ncbi_rank','ncbi_scientific_name_status','ncbi_lineage_status','ncbi_family_label_comparison','ncbi_genus_label_comparison']:
        grouped=defaultdict(lambda:[0,0,0])
        for r in identity:
            k=r[field] or '(empty)';g=grouped[k];g[0]+=1;g[1]+=int(r['sequence_n']);g[2]+=int(r['association_n'])
        for k,g in sorted(grouped.items()): summary.append(dict(zip(['metric','value','taxid_n','sequence_n','association_n'],[field,k,*g])))
    write(out/'06_identity_summary.tsv',summary)
    qc={'taxid_n':len(identity),'sequence_n':len(accession_rows),'association_n':80516,'LandFlora_excluded_from_this_step_n':2516,'NCBI_name_rows':len(aliases),'NCBI_direct_name_rows':sum(r['name_scope']=='direct_taxid' for r in aliases),'NCBI_ancestor_species_name_rows':sum(r['name_scope']=='ancestor_species' for r in aliases),'NCBI_lineage_rows':len(lines),'accession_like_sequence_ids':sum(bool(r['accession_base_candidate']) for r in accession_rows),'review_queue_n':len(issues),'taxonomy_updates_applied':0,'biological_decisions_applied':0,'records_deleted':0}
    write(out/'07_identity_QC.tsv',[{'metric':k,'value':v} for k,v in qc.items()])
    print(json.dumps(qc,indent=2)); print('PASS_NCBI_IDENTITY_EXTRACTION: extraction and counts only; identity and biological decisions pending.')

if __name__=='__main__': main()
