#!/usr/bin/env python3
"""R1 Land Flora categories: use frozen family policy and source evidence, no master edits."""
import argparse, csv, hashlib, json
from collections import Counter
from pathlib import Path

A='Plant host-supported viruses'
B='Non-plant-infecting viruses'
C='Viruses with uncertain plant-host status'
D='Satellite viruses and satellite nucleic acids'
CATEGORIES=[A,B,C,D]
OLD_A='A_plant_infection_supported'
OLD_B='B_plant_associated_not_direct_infection'
CONDITIONAL={'Plant-associated / Plant-infecting (for MP+ lineage)','Plant-infecting (for MP+ lineage)'}
SOURCE='https://doi.org/10.1016/j.molp.2026.07.023'

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows,fields=None):
    if fields is None: fields=list(rows[0])
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def require(ok,msg):
    if not ok: raise ValueError(msg)
def manifest(p,label):
    return dict(input=label,filename=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())

def main():
    root=Path(__file__).resolve().parent.parent
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inventory',type=Path,default=root.parent/'1_baseline/results/03_LandFlora_inventory.tsv')
    ap.add_argument('--family-policy',type=Path,default=root.parent/'2_virus_biological_QC/results/unified_2_5/01_family_policy.tsv')
    ap.add_argument('--taxid-categories',type=Path,default=root.parent/'2_virus_biological_QC/results/unified_2_5/03_taxid_biological_categories.tsv')
    ap.add_argument('--out',type=Path,default=root/'results/landflora_categories')
    args=ap.parse_args()
    rows=read(args.inventory); policies=read(args.family_policy); taxids=read(args.taxid_categories)
    require(len(rows)==2516,'Expected 2516 Land Flora sequences')
    for field in ['sequence_id','landflora_record_id','LF_final_genome_id']:
        require(all(r[field] for r in rows) and len({r[field] for r in rows})==2516,'Non-unique or empty '+field)
    require(len(policies)==77 and len({r['virus_family'] for r in policies})==77,'Expected 77 unique family policy groups')
    policy={r['virus_family']:r for r in policies}
    require(Counter(r['landflora_evidence_tier'] for r in rows)=={OLD_A:841,OLD_B:1675},'Old tier counts changed')
    require(all(r['evidence_match_status']=='unique_match' and r['evidence_match_n']=='1' and r['sequence_id']==r['LF_final_genome_id'] and r['landflora_new_virus_id']==r['LF_new_virus_id'] and r['landflora_author_clade']==r['LF_s4_clade_original'] and r['LF_qc_benchmark_consistent']=='TRUE' and r['LF_qc_pass_consistent']=='TRUE' for r in rows),'Source evidence mismatch')
    require(all((r['landflora_evidence_tier']==OLD_A)==(r['landflora_strict_plant_infection']=='TRUE') for r in rows),'Old strict flag mismatch')
    require(Counter(r['virus_family'] or 'UNCLASSIFIED' for r in rows)=={k:int(p['LandFlora_sequence_n']) for k,p in policy.items() if int(p['LandFlora_sequence_n'])},'Family-policy Land Flora counts differ')
    require(len(taxids)==5979 and len({r['virus_taxid'] for r in taxids})==5979,'TaxID master coverage mismatch')
    totals=Counter(); assoc=Counter(); tn=Counter()
    for r in taxids:
        c=r['virus_biological_category']; require(c in CATEGORIES,'Invalid TaxID category'); totals[c]+=int(r['sequence_n']); assoc[c]+=int(r['association_n']); tn[c]+=1
    require([(tn[c],totals[c],assoc[c]) for c in CATEGORIES]==[(4118,68267,71078),(140,242,242),(1208,3950,4009),(513,5053,5187)],'Accepted 2.5 totals changed')
    out=[]
    for r in rows:
        p=policy[r['virus_family'] or 'UNCLASSIFIED']; s=r['LF_s4_final_taxonomic_classification']; f=p['final_family_policy']
        # The frozen input contains no confirmed satellite or blacklisted family in Land Flora.
        # Abort if this assumption changes; do not silently apply new rules to conflicting data.
        require(f in {'plant_lineage_support','member_or_source_evidence','retain_uncertain_unless_member_evidence'},'Unexpected Land Flora family policy: '+f)
        if s=='Plant-infecting':
            require(r['landflora_evidence_tier']==OLD_A and f!='retain_uncertain_unless_member_evidence','Plant-infecting source conflicts with policy')
            category=A; basis='author_unconditional_plant_infecting'; note='Author clade-level plant-infecting assessment supports inclusion; not individual infection validation.'
        elif s in CONDITIONAL:
            require(r['landflora_evidence_tier']==OLD_A,'Unexpected MP conditional tier')
            category=C; basis='MP_positive_lineage_not_verified_per_genome'; note='Conditional S4 classification; no per-genome movement-protein or MP-positive lineage membership in supplied inventory. Preserve original tier.'
        elif s.startswith('Plant-associated'):
            require(r['landflora_evidence_tier']==OLD_B,'Unexpected plant-associated tier')
            category=C; basis='author_plant_associated_host_uncertain'; note='Plant-associated source assessment without sufficient member-level infection evidence; family label alone does not override source-specific uncertainty.'
        else: raise ValueError('Unrecognized S4 class: '+s)
        flag='none'
        if r['landflora_author_clade']=='K.Hepelivirales.Benyviridae.Benyvirus-sister group':
            flag='sister_group_family_assignment_not_independently_verified'; note+=' Sister-group label does not establish membership in the named formal family; no automatic taxonomy change.'
        if f=='retain_uncertain_unless_member_evidence':
            note+=' Known nonplant-host family background but source-specific plant association and uncertain actual host; no automatic exclusion.'
        out.append(dict(r,virus_biological_category=category,category_evidence_basis=basis,category_decision_note=note,ICTV_family_policy=f,ICTV_Properties_host=p['ICTV_Properties_host'],family_policy_reference=p['policy_reference'],source_reference=SOURCE,taxonomy_scope_flag=flag))
    counts=Counter(r['virus_biological_category'] for r in out)
    require(counts=={A:814,C:1702},'Unexpected category totals; examine before adoption')
    dest=args.out; dest.mkdir(parents=True,exist_ok=True)
    write(dest/'01_LandFlora_category_evidence.tsv',out)
    write(dest/'02_LandFlora_sequence_categories.tsv',[{k:r[k] for k in ['sequence_id','landflora_record_id','virus_biological_category']} for r in out])
    def cross(fields):
        cc=Counter(tuple(r[k] for k in fields) for r in out)
        return [dict(zip(fields,k),sequence_n=n,association_n=n) for k,n in sorted(cc.items())]
    write(dest/'03_old_tier_S4_new_category.tsv',cross(['landflora_evidence_tier','LF_s4_final_taxonomic_classification','virus_biological_category']))
    write(dest/'04_family_category_summary.tsv',cross(['virus_family','ICTV_family_policy','virus_biological_category']))
    write(dest/'05_combined_category_preview.tsv',[dict(virus_biological_category=c,NCBI_VHDB_taxid_n=tn[c],NCBI_VHDB_sequence_n=totals[c],NCBI_VHDB_association_n=assoc[c],LandFlora_sequence_n=counts[c],LandFlora_association_n=counts[c],combined_sequence_n=totals[c]+counts[c],combined_association_n=assoc[c]+counts[c]) for c in CATEGORIES])
    write(dest/'06_targeted_evidence_flags.tsv',[{k:r[k] for k in ['sequence_id','landflora_record_id','virus_family','landflora_author_clade','LF_s4_final_taxonomic_classification','virus_biological_category','category_evidence_basis','taxonomy_scope_flag']} for r in out if r['category_evidence_basis']=='MP_positive_lineage_not_verified_per_genome' or r['taxonomy_scope_flag']!='none'])
    qc=dict(LandFlora_sequence_n=len(out),unique_sequence_n=len({r['sequence_id'] for r in out}),old_A_n=841,old_B_n=1675,new_A_n=counts[A],new_B_n=counts[B],new_C_n=counts[C],new_D_n=counts[D],conditional_MP_unverified_n=sum(r['category_evidence_basis']=='MP_positive_lineage_not_verified_per_genome' for r in out),sister_group_flag_n=sum(r['taxonomy_scope_flag']!='none' for r in out),combined_sequence_n=sum(totals.values())+len(out),combined_association_n=sum(assoc.values())+len(out),master_records_deleted=0,master_taxonomy_updates_applied=0,sequence_level_overrides_applied=0)
    write(dest/'07_LandFlora_QC.tsv',[dict(metric=k,value=v) for k,v in qc.items()])
    write(dest/'00_input_manifest.tsv',[manifest(args.inventory,'LandFlora inventory'),manifest(args.family_policy,'frozen family policy'),manifest(args.taxid_categories,'accepted TaxID categories')])
    print(json.dumps(qc,indent=2)); print('PASS_LANDFLORA_CATEGORIES: source-supported categories; Stage20 unchanged; sequence overrides pending.')
if __name__=='__main__': main()
