#!/usr/bin/env python3
"""R1 Step 2.4.3: evidence-backed classification proposals, not master edits."""
import argparse,csv,hashlib,json
from collections import defaultdict,Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RANKS=['realm','kingdom','phylum','class','order','family','genus']
EIGHT={'2683337','2735225','2814344','2970223','2976692','3014457','3135311','3366667'}
MICRO={'2740150','2740151','2740154','2740155'}
CONFLICT={'multiple_accession_species','accession_name_or_version_discordance','name_evidence_discordance'}
VMR='VMR_MSL41.v1.20260729.xlsx; https://ictv.global/vmr'
MICROREF='https://ictv.global/taxonomy/taxondetails?taxnode_id=202403855&taxon_name=Microviridae; https://ictv.global/taxonomy/etymology?page=5; https://doi.org/10.1186/s40793-022-00453-x'
COCOREF='https://ictv.global/report/chapter/metaxyviridae/metaxyviridae; https://doi.org/10.1038/s41598-018-23739-y'
PEPPERREF='https://doi.org/10.1094/PDIS-03-17-0418-RE; https://doi.org/10.1094/PDIS-06-18-1076-PDN'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows,fields=None):
 with p.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def req(test,msg):
 if not test:raise RuntimeError(msg)
def group(rows,k='virus_taxid'):
 d=defaultdict(list)
 for r in rows:d[r[k]].append(r)
 return d
def joined(xs):return ';'.join(sorted(set(x for x in xs if x)))
def common(rows,key):
 s={r[key] for r in rows};return next(iter(s)) if len(s)==1 and '' not in s else ''
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--out',type=Path);a=p.parse_args();root=a.root;out=a.out or root/'results/taxonomy_2_4_3';req(not out.exists(),f'Output exists: {out}')
 paths=[root/'results/vmr_2_4_2'/n for n in ['01_taxid_secondary_match.tsv','02_VMR_candidate_records.tsv','03_name_match_evidence.tsv','04_accession_match_evidence.tsv','05_review_queue.tsv','08_Microviridae_evidence.tsv']]+[root/'results/ncbi_2_4_1'/n for n in ['04_taxid_sequence_accession_index.tsv','05_identity_review_queue.tsv']]
 d,c,n,acc,q,m,seq,nq=map(read,paths);ids={r['virus_taxid'] for r in d};req(len(d)==len(ids)==5979 and sum(int(r['sequence_n']) for r in d)==77512 and sum(int(r['association_n']) for r in d)==80516,'TaxID totals mismatch')
 req(len(c)==5425 and len(n)==13037 and len(acc)==3105 and len(q)==3278 and len(m)==4 and len(nq)==12,'Evidence tables differ from reviewed inputs');req(len(seq)==len({r['sequence_id'] for r in seq})==77512,'Sequence index mismatch')
 S,C,A,N=map(group,[seq,c,acc,n]); req(set(S)==ids,'TaxID universe mismatch');req(all(len(S[r['virus_taxid']])==int(r['sequence_n']) for r in d),'Sequence membership mismatch')
 req({r['virus_taxid'] for r in d if r['match_status']=='taxonomy_conflict'}==EIGHT,'Original eight changed');req({r['virus_taxid'] for r in m}==MICRO,'Microviridae changed')
 conflictids={r['virus_taxid'] for r in d if r['second_match_status'] in CONFLICT};req(len(conflictids)==33,'Conflict count mismatch')
 priority=EIGHT|MICRO|conflictids|{r['virus_taxid'] for r in nq}|{r['virus_taxid'] for r in d if r['ncbi_rank'] in ('family','genus')};req(len(priority)==51,'Priority count mismatch')
 D=[]; seq_review=[]; fills=[]
 for r in d:
  t=r['virus_taxid']; old={k:r['virus_'+k] for k in RANKS}; new=old.copy(); status=r['second_match_status']; chosen=r['second_candidate_ICTV_ID']; cand={k:r['second_candidate_'+k] for k in RANKS}; cs=C[t]; aa=A[t]; nn=N[t]
  covered={x['sequence_id'] for x in aa if x['ICTV_ID']==chosen and x['accession_match'] in ('base_only','exact_version')}; whole=len(covered)==int(r['sequence_n']); rank=r['ncbi_rank']; common_f=common(cs,'Family');common_g=common(cs,'Genus');species_n=len({x['ICTV_ID'] for x in cs}); action='retain_original_no_new_adoption';note='No targeted path change; retain candidate evidence for later biological review.';ref=VMR; scope='none'; formal=''; entity='pending';host='pending'; merge='not_merged'
  if r['ncbi_taxid_status']=='merged':merge='record_resolved_id_do_not_rekey';
  if t in EIGHT:
   req(status=='unique_accession_candidate' and covered and cand['family']==r['ncbi_family'] and cand['genus']==r['ncbi_genus'] and all(cand.values()),f'Original conflict evidence changed {t}')
   new=cand.copy();formal=r['second_candidate_species'];scope='taxid_path';action='recommend_VMR_path_correction';note='VMR accession base and name; NCBI family/genus agree. TaxID-level path proposal, not independent validation of every sequence.'
  elif t in MICRO:
   req(r['ncbi_class']=='Microviricetes','Microviricetes NCBI evidence changed')
   new=dict(zip(RANKS,['Volvereviria','Sangervirae','Phixviricota','Microviricetes','Gokushovirales' if t in {'2740154','2740155'} else '','',''])); req(not new['order'] or new['order']==r['ncbi_order'],'Micro order evidence changed'); action='recommend_historical_higher_path';scope='taxid_path';ref=MICROREF;note='ICTV historical promotion plus NCBI class/order support; lower rank not confirmed. No new phylogenetic classification.';host='bacterial_lineage_supported_candidate'
  elif t=='2161882':
   action='sequence_only_Cofodevirus_reference';scope='sequence_only';ref=VMR+'; '+COCOREF;note='MF926434.1 is listed by current ICTV as DNA-R of Cofodevirus kokonas; MF926435.1 not directly listed. Original study described CFDAR as alphasatellite; entity type must be independently reviewed. Do not propagate to both records.';entity='component_vs_satellite_review'
  elif t in conflictids:
   scope='sequence_review';action='retain_TaxID_flag_species_discordance';note='Retain all species candidates; no unique species assignment. Common family/genus are evidence context only.'
   if t=='1387160':action='cross_family_identity_conflict';note='KC769819/KC769820 support Begomovirus, LT220496 supports Polerovirus; two distinct families and genome types. Do not use pooled TaxID as a single virus without resolution.';ref=VMR+'; '+PEPPERREF
   elif status=='multiple_accession_species':action='multiple_species_within_TaxID';note='Multiple VMR species via different accessions; preserve sequence-level matches; avoid collapsing to one formal species. Evaluate operational-unit sensitivity in Stage 4.'
   elif status=='accession_name_or_version_discordance':action='accession_name_discordance';note='Accession and name evidence disagree. Do not propagate a sequence match to whole TaxID.'
   else:action='name_discordance';note='Competing name/ancestor candidates; no direct accession support for resolving species.'
  elif rank in ('family','genus'):
   action='higher_rank_operational_unit_review';scope='sequence_review';note='NCBI identity is a family/genus node, not a virus/species identity; retain but flag for virus-level analysis eligibility.'
  elif t=='2950842':
   action='NCBI_family_difference_unresolved';note='Original Ourmiaviridae/Ourmiavirus versus NCBI Botourmiaviridae; no VMR candidate. Do not substitute family without species evidence.'
  elif chosen and (not old['family'] or not old['genus']) and cand['family'] and cand['genus'] and not any(old[k] and cand[k] and old[k]!=cand[k] for k in RANKS) and species_n==1:
   # Missing ranks may be filled if the complete family/genus pair is corroborated by NCBI, or every sequence directly matches a single VMR species.
   corroborated=cand['family']==r['ncbi_family'] and cand['genus']==r['ncbi_genus']
   if (corroborated or (whole and status=='unique_accession_candidate')):
    new={k:old[k] or cand[k] for k in RANKS};formal=r['second_candidate_species'];action='recommend_missing_rank_fill';scope='taxid_path';note='Unique VMR species; no existing rank conflict; '+('NCBI family/genus corroboration.' if corroborated else 'All indexed sequences have direct accession-base support.');fills.append(t)
  if t=='3430811':formal=r['second_candidate_species'];action='recommend_formal_species_spelling';note='Mersevirus merculiaris historical label; VMR and NCBI support Mersevirus mercurialis. Preserve original label.';scope='formal_species_annotation'
  if t=='565624':action='record_NCBI_merge_only';note='NCBI merged into 3240558, which is already present in D0. Keep original TaxID; evaluate re-key/dedup separately in Stage 4.'
  changes=joined(k for k in RANKS if old[k]!=new[k]);
  rr={'virus_taxid':t,'sequence_n':r['sequence_n'],'association_n':r['association_n'],'original_virus_label':r['virus_species'],'ncbi_scientific_name':r['ncbi_scientific_name'],'ncbi_rank':rank,'ncbi_resolved_taxid':r['ncbi_resolved_taxid'],'taxid_merge_status':merge,'priority_review':str(t in priority).upper(),'second_match_status':status,'candidate_ICTV_ID':chosen,'candidate_formal_species':r['second_candidate_species'],'all_candidate_species':joined(x['Species'] for x in cs),'candidate_species_n':species_n,'common_candidate_family':common_f,'common_candidate_genus':common_g,'direct_accession_sequence_n':len(covered),'direct_accession_any_species_n':len({x['sequence_id'] for x in aa if x['accession_match']!='version_conflict'}),'all_sequence_accession_supported':str(whole).upper(),'classification_action':action,'proposal_scope':scope,'changed_ranks':changes,'recommended_formal_species_annotation':formal,'entity_review_hint':entity,'host_review_hint':host,'decision_note':note,'reference':ref,'taxonomy_master_modified':'FALSE','inclusion_decision':'not_assessed'}
  rr.update({'original_'+k:old[k] for k in RANKS});rr.update({'proposed_'+k:new[k] for k in RANKS});D.append(rr)
  if t in priority:
   for s in S[t]:
    hits=[x for x in aa if x['sequence_id']==s['sequence_id']]; hids={x['ICTV_ID'] for x in hits if x['accession_match']!='version_conflict'}; csub=[x for x in cs if x['ICTV_ID'] in hids];
    seq_review.append({'virus_taxid':t,'sequence_id':s['sequence_id'],'taxid_action':action,'direct_match_ICTV_IDs':joined(hids),'direct_match_species':joined(x['Species'] for x in csub),'direct_match_family':joined(x['Family'] for x in csub),'direct_match_genus':joined(x['Genus'] for x in csub),'accession_match_type':joined(x['accession_match'] for x in hits),'sequence_evidence_status':'unique_direct_candidate' if len(hids)==1 else 'multiple_direct_candidates' if len(hids)>1 else 'no_direct_VMR_match','reference':ref})
 req(len(D)==5979 and len({r['virus_taxid'] for r in D})==5979,'Output universe mismatch');req(len(fills)>0,'No fills identified');req(len(seq_review)==sum(int(r['sequence_n']) for r in d if r['virus_taxid'] in priority),'Priority sequence coverage mismatch')
 out.mkdir(parents=True);write(out/'00_input_manifest.tsv',[{'file':str(p.relative_to(root)),'sha256':sha(p)} for p in paths]);write(out/'01_taxid_classification_review.tsv',D);write(out/'02_priority_identity_review.tsv',[r for r in D if r['priority_review']=='TRUE']);write(out/'03_recommended_taxonomy_changes.tsv',[r for r in D if r['changed_ranks'] or r['recommended_formal_species_annotation'] or r['taxid_merge_status']!='not_merged']);write(out/'04_priority_sequence_evidence.tsv',seq_review);write(out/'05_conflict_review.tsv',[r for r in D if r['virus_taxid'] in conflictids]);
 summary=defaultdict(lambda:[0,0,0]);
 for r in D:
  v=summary[r['classification_action']];v[0]+=1;v[1]+=int(r['sequence_n']);v[2]+=int(r['association_n'])
 write(out/'06_review_summary.tsv',[dict(zip(['classification_action','taxid_n','sequence_n','association_n'],[k,*v])) for k,v in sorted(summary.items())]);qc={'taxid_n':len(D),'sequence_n':77512,'association_n':80516,'priority_taxid_n':len(priority),'priority_sequence_n':len(seq_review),'original_conflict_path_recommendations_n':sum(r['classification_action']=='recommend_VMR_path_correction' for r in D),'historical_Microviridae_recommendations_n':sum(r['classification_action']=='recommend_historical_higher_path' for r in D),'missing_rank_fill_recommendations_n':len(fills),'taxid_path_change_proposals_n':sum(bool(r['changed_ranks']) for r in D),'identity_conflict_taxid_n':len(conflictids),'multiple_accession_species_taxid_n':sum(r['classification_action'] in ('multiple_species_within_TaxID','cross_family_identity_conflict') for r in D),'merged_taxid_n':sum(r['taxid_merge_status']!='not_merged' for r in D),'higher_rank_review_n':sum(r['classification_action']=='higher_rank_operational_unit_review' for r in D),'taxonomy_master_updates_applied':0,'final_biological_decisions_applied':0,'records_deleted':0};write(out/'07_review_QC.tsv',[{'metric':k,'value':v} for k,v in qc.items()]);print(json.dumps(qc,indent=2));print('PASS_TAXONOMY_REVIEW_PROPOSALS: evidence and proposed paths only; D0 unchanged.')
if __name__=='__main__':main()
