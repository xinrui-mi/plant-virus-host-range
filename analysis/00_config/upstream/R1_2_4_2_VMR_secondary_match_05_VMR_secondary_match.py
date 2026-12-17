#!/usr/bin/env python3
"""R1 2.4.2: exact accession/name evidence; no taxonomic adoption or exclusions."""
from pathlib import Path
from collections import defaultdict, Counter
import argparse, csv, hashlib, json, re, runpy, tempfile

ROOT=Path(__file__).resolve().parents[1]
# Reuse exactly the accepted Step 2.1 workbook parser and normalizer.
P=runpy.run_path(str(ROOT/'scripts/01_VMR_precheck.py'))
norm=P['norm']; xlsx_sheet=P['xlsx_sheet']; host_class=P['host_class']
ACC=re.compile(r'(?<![A-Za-z0-9_])([A-Z]{1,6}_?[A-Z]{0,6}[0-9]{4,})(?:\.([0-9]+))?(?![A-Za-z0-9_])')
NAME_CLASSES={'scientific name','synonym','equivalent name','genbank synonym'}
RANKS=['realm','kingdom','phylum','class','order','family','genus']

def require(ok, msg):
    if not ok: raise RuntimeError(msg)

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        r=csv.DictReader(f,delimiter='\t')
        require(r.fieldnames and len(set(r.fieldnames))==len(r.fieldnames),f'Invalid header: {path}')
        out=list(r)
        require(all(None not in x and None not in x.values() for x in out),f'Malformed rows: {path}')
        return out

def write(path, rows, fields):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n'); w.writeheader(); w.writerows(rows)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def join(xs): return ';'.join(sorted(set(str(x) for x in xs if x)))

def make_index(vmr):
    names=defaultdict(set); accessions=defaultdict(set); species=defaultdict(set)
    for i,r in enumerate(vmr):
        species[r['ICTV_ID']].add(i)
        for n in [r['Species']]+r['Virus name(s)'].split(';'):
            if norm(n): names[norm(n)].add(i)
        for m in ACC.finditer(r['Virus GENBANK accession']):
            accessions[m.group(1)].add((i,m.group(2) or ''))
    return names,accessions,species

def evaluate(identity, aliases, seqs, vmr, idx):
    names,accessions,species=idx
    t=identity['virus_taxid']; evidence=defaultdict(set); acc_hits=[]; name_hits=[]
    # Source-label evidence is kept separate from direct/ancestor NCBI evidence.
    name_inputs={('original_label',identity['virus_species'],'original_label','')}
    for a in aliases:
        if a['ncbi_name_class'] in NAME_CLASSES:
            name_inputs.add((a['name_scope'],a['ncbi_name'],a['ncbi_name_class'],a['name_taxid']))
    for scope,n,cls,nt in sorted(name_inputs):
        for i in sorted(names.get(norm(n),())):
            evidence[i].add(scope)
            name_hits.append({'virus_taxid':t,'name_scope':scope,'name_class':cls,'name_taxid':nt,'matched_name':n,'ICTV_ID':vmr[i]['ICTV_ID'],'Isolate ID':vmr[i]['Isolate ID']})
    for s in seqs:
        base=s['accession_base_candidate']; v=s['accession_version_candidate']
        if not base:continue
        for i,vv in sorted(accessions.get(base,())):
            status='base_only' if not v or not vv else 'exact_version' if v==vv else 'version_conflict'
            evidence[i].add('accession_'+status)
            acc_hits.append({'virus_taxid':t,'sequence_id':s['sequence_id'],'accession_base':base,'input_version':v,'VMR_version':vv,'accession_match':status,'ICTV_ID':vmr[i]['ICTV_ID'],'Isolate ID':vmr[i]['Isolate ID']})
    def ids(scope):return {vmr[i]['ICTV_ID'] for i,e in evidence.items() if scope & e}
    ai=ids({'accession_exact_version','accession_base_only'}); av=ids({'accession_version_conflict'}); di=ids({'direct_taxid'}); pi=ids({'ancestor_species'}); oi=ids({'original_label'}); allids=ai|av|di|pi|oi
    # Conflicting evidence is never silently discarded; unversioned base matches are not sequence identity proofs.
    flags=[]; chosen=''; selected=[]
    if av: flags.append('accession_version_difference_present')
    if ai:
        if len(ai)>1:status='multiple_accession_species'
        elif any(x and not ai.intersection(x) for x in [di,pi,oi,av]):status='accession_name_or_version_discordance'
        else:chosen=next(iter(ai));status='unique_accession_candidate'
    elif av: status='accession_version_review'
    else:
        sets=[x for x in [di,pi,oi] if x]
        inter=set.intersection(*sets) if sets else set()
        if not sets:status='unmatched'
        elif not inter:status='name_evidence_discordance'
        elif len(inter)>1:status='ambiguous_name_species'
        else:
            chosen=next(iter(inter));status='unique_direct_name_candidate' if chosen in di else 'unique_ancestor_species_candidate' if chosen in pi else 'unique_original_label_candidate'
    if chosen:
        # Host sources are those of directly matched rows, not an automatic species-level host assignment.
        selected=[i for i in evidence if vmr[i]['ICTV_ID']==chosen]
        if ai: selected=[i for i in selected if evidence[i]&{'accession_exact_version','accession_base_only'}]
        else:
            priority='direct_taxid' if chosen in di else 'ancestor_species' if chosen in pi else 'original_label'
            selected=[i for i in selected if priority in evidence[i]]
        paths={tuple(vmr[i][k.capitalize()] for k in RANKS) for i in species[chosen]}
        if len(paths)!=1:flags.append('VMR_species_path_conflict')
        for k in RANKS:
            vals={vmr[i][k.capitalize()] for i in species[chosen] if vmr[i][k.capitalize()]}
            for prefix in ['virus_','ncbi_']:
                old=identity.get(prefix+k,'')
                if old and vals and norm(old) not in {norm(x) for x in vals}:flags.append(prefix+k+'_different')
        if identity['ncbi_rank'] in {'family','genus'}:flags.append('input_higher_rank_not_species')
        if identity['ncbi_taxid_status']!='found':flags.append('NCBI_'+identity['ncbi_taxid_status'])
        if len(allids)>1:flags.append('alternative_species_candidates_present')
    if identity['ncbi_taxid_status']!='found' and 'NCBI_'+identity['ncbi_taxid_status'] not in flags:flags.append('NCBI_'+identity['ncbi_taxid_status'])
    if identity['family_reference_label']=='Microviridae':flags.append('historical_Microviridae')
    if identity['ncbi_family_label_comparison']=='different_label':flags.append('original_NCBI_family_difference')
    if identity['ncbi_genus_label_comparison']=='different_label':flags.append('original_NCBI_genus_difference')
    # Preserve previous candidate explicitly to detect a changed preferred candidate.
    prev={x for x in identity['candidate_ICTV_ID'].split(';') if x}
    if chosen and prev and chosen not in prev:flags.append('different_from_step2_1_candidate')
    matched_hosts={vmr[i]['Host source'] for i in selected}
    species_hosts={vmr[i]['Host source'] for i in species.get(chosen,set())}
    acc_seq={a['sequence_id'] for a in acc_hits if a['ICTV_ID']==chosen and a['accession_match']!='version_conflict'}
    summary={**identity,'second_match_status':status,'second_candidate_ICTV_ID':chosen,'second_candidate_species':join(vmr[i]['Species'] for i in selected),'second_all_candidate_ICTV_IDs':join(allids),'second_accession_ICTV_IDs':join(ai),'second_version_conflict_ICTV_IDs':join(av),'second_direct_name_ICTV_IDs':join(di),'second_ancestor_name_ICTV_IDs':join(pi),'second_original_name_ICTV_IDs':join(oi),'second_selected_matched_host_source':join(matched_hosts),'second_selected_host_group':'+'.join(sorted({host_class(x) for x in matched_hosts})),'second_species_context_host_source':join(species_hosts),'second_accession_supported_sequence_n':len(acc_seq),'second_review_flags':join(flags),'second_identity_decision':'pending_verification'}
    for k in RANKS:summary['second_candidate_'+k]=join(vmr[i][k.capitalize()] for i in species.get(chosen,set()))
    detail=[{'virus_taxid':t,'ICTV_ID':vmr[i]['ICTV_ID'],'Isolate ID':vmr[i]['Isolate ID'],'Species':vmr[i]['Species'],'Family':vmr[i]['Family'],'Genus':vmr[i]['Genus'],'Virus name(s)':vmr[i]['Virus name(s)'],'Virus GENBANK accession':vmr[i]['Virus GENBANK accession'],'Host source':vmr[i]['Host source'],'evidence_routes':join(e),'preferred_species_candidate':str(bool(chosen and vmr[i]['ICTV_ID']==chosen)).upper(),'selected_host_evidence_row':str(i in selected).upper()} for i,e in sorted(evidence.items())]
    return summary,detail,name_hits,acc_hits

def self_test(vmr,idx):
    # Real workbook accession and exact name; synthetic TaxID input only.
    row=next(r for r in vmr if ACC.fullmatch(r['Virus GENBANK accession']) and len(idx[1][ACC.fullmatch(r['Virus GENBANK accession']).group(1)])==1 and r['Species'])
    base=ACC.fullmatch(row['Virus GENBANK accession']).group(1)
    ident={k:'' for k in ['virus_species','candidate_ICTV_ID','family_reference_label','ncbi_family_label_comparison','ncbi_genus_label_comparison']}
    ident.update(virus_taxid='1',ncbi_rank='species',ncbi_taxid_status='found')
    seq=[{'sequence_id':base+'.1','accession_base_candidate':base,'accession_version_candidate':'1'}]
    a,d,n,s=evaluate(ident,[],seq,vmr,idx); require(a['second_candidate_ICTV_ID']==row['ICTV_ID'],'Accession test failed')
    require(a['second_accession_supported_sequence_n']==1,'Accession count test failed')
    a,*_=evaluate(ident,[],[],vmr,idx); require(a['second_match_status']=='unmatched','Unmatched test failed')
    ident['virus_species']=row['Species']; a,*_=evaluate(ident,[],[],vmr,idx);require(row['ICTV_ID'] in a['second_original_name_ICTV_IDs'].split(';'),'Name test failed')
    # Deliberately disagree with the direct name, and test version differences separately.
    other=next(r for r in vmr if r['ICTV_ID']!=row['ICTV_ID'] and {vmr[i]['ICTV_ID'] for i in idx[0][norm(r['Species'])]}=={r['ICTV_ID']})
    ident['virus_species']=other['Species']; a,*_=evaluate(ident,[],seq,vmr,idx); require(a['second_match_status']=='accession_name_or_version_discordance','Discordance test failed')
    ident['virus_species']=''; alias=[{'name_scope':'ancestor_species','ncbi_name':other['Species'],'ncbi_name_class':'scientific name','name_taxid':'2'}]
    a,*_=evaluate(ident,alias,[],vmr,idx);require(a['second_match_status']=='unique_ancestor_species_candidate','Ancestor name test failed')
    print('PASS_SELF_TEST_REAL_VMR_SYNTHETIC_IDENTITIES')

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--self-test',action='store_true');ap.add_argument('--vmr',type=Path,default=ROOT/'input/VMR_MSL41.v1.20260729.xlsx');ap.add_argument('--ncbi',type=Path,default=ROOT/'results/ncbi_2_4_1');ap.add_argument('--out',type=Path,default=ROOT/'results/vmr_2_4_2');a=ap.parse_args()
    require(sha(a.vmr)=='b79b5d82a1b3b8e9dd5e19afe8fe1a8f441267474918a7cefa8ae4913adf45bb','VMR SHA256 mismatch with accepted Step 2.1 workbook')
    vmr=xlsx_sheet(a.vmr,'VMR MSL41'); require(len(vmr)==19285 and len({r['ICTV_ID'] for r in vmr})==17554 and all(r['ICTV_ID'] for r in vmr),'VMR count mismatch');idx=make_index(vmr)
    if a.self_test:self_test(vmr,idx);return
    require(not a.out.exists(),f'Output exists: {a.out}; use --out new path')
    files=[a.ncbi/n for n in ['01_taxid_NCBI_identity.tsv','02_NCBI_names_long.tsv','04_taxid_sequence_accession_index.tsv']]
    identities, aliases, seqs=map(read,files)
    ids={r['virus_taxid'] for r in identities};require(len(identities)==len(ids)==5979,'TaxID count mismatch');require(sum(int(r['sequence_n']) for r in identities)==77512 and sum(int(r['association_n']) for r in identities)==80516,'Input totals mismatch');require(len(aliases)==11443 and len(seqs)==77512 and len({r['sequence_id'] for r in seqs})==77512,'Name or sequence counts mismatch')
    na=defaultdict(list);sa=defaultdict(list)
    for r in aliases:na[r['virus_taxid']].append(r)
    for r in seqs:sa[r['virus_taxid']].append(r)
    require(set(na)==set(sa)==ids,'Input TaxID universe mismatch')
    require(all(len(sa[r['virus_taxid']])==int(r['sequence_n']) for r in identities),'TaxID sequence counts mismatch')
    out=[]; detail=[];nh=[];ah=[]
    for r in identities:
        require(r['taxonomy_adoption']=='not_applied' and r['inclusion_decision']=='not_assessed','Input already altered')
        s,d,n,h=evaluate(r,na[r['virus_taxid']],sa[r['virus_taxid']],vmr,idx);out.append(s);detail.extend(d);nh.extend(n);ah.extend(h)
    # Avoid overwriting a previous run and write only after checks.
    a.out.mkdir(parents=True)
    def put(name,rows,fields=None):write(a.out/name,rows,fields or list(rows[0]))
    put('00_input_manifest.tsv',[{'path':str(p),'sha256':sha(p)} for p in [a.vmr,*files,ROOT/'scripts/01_VMR_precheck.py']])
    put('01_taxid_secondary_match.tsv',out)
    put('02_VMR_candidate_records.tsv',detail,['virus_taxid','ICTV_ID','Isolate ID','Species','Family','Genus','Virus name(s)','Virus GENBANK accession','Host source','evidence_routes','preferred_species_candidate','selected_host_evidence_row'])
    put('03_name_match_evidence.tsv',nh,['virus_taxid','name_scope','name_class','name_taxid','matched_name','ICTV_ID','Isolate ID'])
    put('04_accession_match_evidence.tsv',ah,['virus_taxid','sequence_id','accession_base','input_version','VMR_version','accession_match','ICTV_ID','Isolate ID'])
    q=[r for r in out if not r['second_candidate_ICTV_ID'] or r['second_review_flags'] or r['second_match_status']=='unique_ancestor_species_candidate']
    put('05_review_queue.tsv',q,list(out[0]))
    sm=defaultdict(lambda:[0,0,0]); transitions=defaultdict(lambda:[0,0,0])
    for r in out:
        for g in [sm[(r['second_match_status'],r['second_selected_host_group'])],transitions[(r['match_status'],r['second_match_status'])]]:
            g[0]+=1;g[1]+=int(r['sequence_n']);g[2]+=int(r['association_n'])
    put('06_secondary_match_summary.tsv',[dict(zip(['second_match_status','second_selected_host_group','taxid_n','sequence_n','association_n'],[*k,*v])) for k,v in sorted(sm.items())])
    put('07_match_transition.tsv',[dict(zip(['first_match_status','second_match_status','taxid_n','sequence_n','association_n'],[*k,*v])) for k,v in sorted(transitions.items())])
    micro=[r for r in out if r['family_reference_label']=='Microviridae'];put('08_Microviridae_evidence.tsv',micro,list(out[0]))
    qc={'taxid_n':len(out),'sequence_n':sum(int(r['sequence_n']) for r in out),'association_n':sum(int(r['association_n']) for r in out),'candidate_taxid_n':sum(bool(r['second_candidate_ICTV_ID']) for r in out),'unique_accession_candidate_taxid_n':sum(r['second_match_status']=='unique_accession_candidate' for r in out),'directly_accession_matched_sequences_n':sum(int(r['second_accession_supported_sequence_n']) for r in out),'review_queue_n':len(q),'taxonomy_updates_applied':0,'biological_decisions_applied':0,'records_deleted':0}
    put('09_secondary_match_QC.tsv',[{'metric':k,'value':v} for k,v in qc.items()]);print(json.dumps(qc,indent=2));print('PASS_SECONDARY_MATCH: candidate evidence only; no taxonomy or biological decisions applied.')

if __name__=='__main__':main()
