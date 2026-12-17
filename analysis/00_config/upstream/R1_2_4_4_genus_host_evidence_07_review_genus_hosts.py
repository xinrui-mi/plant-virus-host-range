#!/usr/bin/env python3
"""Step 2.4.4: targeted report-backed genus priors, not infection verification or exclusion."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,hashlib,importlib,json
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/genus_2_4_4'
files=[ROOT/'input/02_taxid_inventory.tsv',ROOT/'input/VMR_MSL41.v1.20260729.xlsx',ROOT/'input/03_genus_report_evidence_20261202.tsv',ROOT/'results/vmr_2_4_2/01_taxid_secondary_match.tsv',ROOT/'results/taxonomy_2_4_3/01_taxid_classification_review.tsv',ROOT/'results/family_2_2/01_family_biological_reference.tsv']
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:
  d=csv.DictReader(f,delimiter='\t'); rows=list(d)
  assert d.fieldnames and len(set(d.fieldnames))==len(d.fieldnames) and all(None not in x and None not in x.values() for x in rows),p
  return rows
def idx(rows,key):
 d={r[key]:r for r in rows}; assert len(d)==len(rows) and all(d); return d
def counts(rows):return len(rows),sum(int(x['sequence_n']) for x in rows),sum(int(x['association_n']) for x in rows)
def summary(rows,keys):
 d=defaultdict(list)
 for x in rows:d[tuple(x[k] for k in keys)].append(x)
 return [dict(zip(keys,k),**dict(zip(('taxid_n','sequence_n','association_n'),counts(v)))) for k,v in sorted(d.items())]
def write(name,rows,fields=None):
 with (OUT/name).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def sem(x):return ';'.join(sorted(set(x)-{''}))
orig=idx(read(files[0]),'virus_taxid'); m=idx(read(files[3]),'virus_taxid'); t=idx(read(files[4]),'virus_taxid'); fam=idx(read(files[5]),'virus_family')
assert set(orig)==set(m)==set(t) and counts(list(m.values()))==(5979,77512,80516)
for tid in orig:
 assert all(m[tid][k]==v for k,v in orig[tid].items()),tid
 assert all(t[tid][k]==m[tid][k] for k in ('sequence_n','association_n','second_match_status')),tid
refs=read(files[2]); ref={(x['family'],x['genus']):x for x in refs}; assert len(ref)==len(refs)
vmr=importlib.import_module('01_VMR_precheck').xlsx_sheet(files[1],'VMR MSL41'); assert len(vmr)==19285
vg=defaultdict(list)
for x in vmr:vg[x['Family'],x['Genus']].append(x)
# Retain reports even when a named genus has no current VMR entry. Never infer current placement from a report.
rr=[]; groups=defaultdict(list)
for tid,x in m.items():
 q=t[tid]; f,g=q['proposed_family'],q['proposed_genus']; key=(f,g); vs=vg.get(key,[]) if all(key) else []
 obs={h.strip() for v in vs if '(S)' not in v['Host source'] for h in v['Host source'].split(',') if h.strip()}
 src=Counter(v['Host source'] for v in vs if '(S)' in v['Host source'] or not v['Host source'])
 e=ref.get(key,{})
 identity_concordant=bool(f and g and x['ncbi_family']==f and x['ncbi_genus']==g and x['ncbi_rank'] in {'species','no rank'} and x['ncbi_taxid_status']=='found')
 status=x['second_match_status']; host=x['second_selected_host_group']; act=q['classification_action']; route=e.get('report_route','not_targeted')
 # A report-backed genus prior is limited to unmatched members with concordant genus/family and no known contrary VMR host observation.
 if act in {'cross_family_identity_conflict','multiple_species_within_TaxID','accession_name_discordance','name_discordance','higher_rank_operational_unit_review','sequence_only_Cofodevirus_reference','NCBI_family_difference_unresolved'} or not (status=='unmatched' or status.startswith('unique_')):
  decision='identity_or_entity_review_first'
 elif x['family_review_route']=='satellite_entity_review':decision='satellite_entity_review'
 elif x['family_review_route'] in {'bacterial_lineage_prior','historical_taxonomy_review'}:decision='bacterial_lineage_review'
 elif status.startswith('unique_'):
  decision='species_candidate_'+host
 elif route=='plant_lineage_report' and identity_concordant and 'plants' in obs and obs<={'plants','invertebrates'}:
  decision='unmatched_report_supported_plant_genus_prior'
 elif route in {'mixed_member_review','green_algae_scope_review','uncertain_member_review','fungal_lineage_report','protist_lineage_report'}:
  decision='unmatched_'+route
 elif x['family_review_route']=='plant_lineage_prior':decision='unmatched_family_prior_review'
 elif not f or not g:decision='unmatched_missing_family_or_genus'
 elif obs=={'plants'}:decision='unmatched_VMR_observation_only'
 else:decision='unmatched_remaining_member_review'
 r=dict(virus_taxid=tid,virus_label=x['virus_species'],sequence_n=x['sequence_n'],association_n=x['association_n'],original_family=x['virus_family'],original_genus=x['virus_genus'],proposed_family=f,proposed_genus=g,ncbi_family=x['ncbi_family'],ncbi_genus=x['ncbi_genus'],ncbi_rank=x['ncbi_rank'],second_match_status=status,second_selected_host_group=host,classification_action=act,family_review_route=x['family_review_route'],VMR_genus_record_n=len(vs),VMR_genus_species_n=len({v['ICTV_ID'] for v in vs}),VMR_genus_known_hosts=sem(obs),VMR_genus_source_counts=';'.join(f'{a or "MISSING"}={b}' for a,b in sorted(src.items())),NCBI_genus_family_concordant=str(identity_concordant).upper(),report_route=route,reference_url=e.get('reference_url',''),evidence_summary=e.get('evidence_summary',''),genus_review_action=decision,final_biological_decision='pending',inclusion_decision='not_assessed')
 rr.append(r);groups[key].append(r)
assert counts(rr)==(5979,77512,80516)
assert all(x['final_biological_decision']=='pending' and x['inclusion_decision']=='not_assessed' for x in rr)
# Summarize all current/proposed family-genus groups; missing labels kept distinct by family.
profiles=[]
for (f,g),rs in sorted(groups.items()):
 a=rs[0]; profiles.append(dict(proposed_family=f,proposed_genus=g,**dict(zip(('taxid_n','sequence_n','association_n'),counts(rs))),unmatched_taxid_n=sum(x['second_match_status']=='unmatched' for x in rs),report_supported_unmatched_taxid_n=sum(x['genus_review_action']=='unmatched_report_supported_plant_genus_prior' for x in rs),**{k:a[k] for k in ('VMR_genus_record_n','VMR_genus_species_n','VMR_genus_known_hosts','VMR_genus_source_counts','report_route','reference_url','evidence_summary')}))
priors=[x for x in rr if x['genus_review_action']=='unmatched_report_supported_plant_genus_prior']
# Exact inputs recorded for traceability; never modify preceding data.
OUT.mkdir(parents=True,exist_ok=True)
write('00_input_manifest.tsv',[dict(file=str(p.relative_to(ROOT)),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])
write('01_taxid_genus_evidence.tsv',rr)
write('02_genus_reference_coverage.tsv',profiles)
write('03_report_supported_genus_prior.tsv',priors,list(rr[0]))
write('04_genus_review_summary.tsv',summary(rr,['genus_review_action']))
write('05_report_supported_genus_summary.tsv',summary(priors,['proposed_family','proposed_genus']))
qc=dict(taxid_n=5979,sequence_n=77512,association_n=80516,reference_genus_n=len(ref),reference_genus_present_in_VMR_n=sum(k in vg for k in ref),reference_genus_present_in_input_n=sum(k in groups for k in ref),all_family_genus_groups_n=len(groups),report_supported_unmatched_taxid_n=len(priors),report_supported_unmatched_sequence_n=counts(priors)[1],report_supported_unmatched_association_n=counts(priors)[2],final_biological_decisions_applied=0,taxonomy_updates_applied=0,records_deleted=0)
write('06_genus_QC.tsv',[dict(metric=k,value=v) for k,v in qc.items()]);print(json.dumps(qc,indent=2));print('PASS_GENUS_EVIDENCE: conditional lineage priors only; D0 unchanged.')
