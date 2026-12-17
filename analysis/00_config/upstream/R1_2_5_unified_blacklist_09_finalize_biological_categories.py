"""R1 Step 2.5: unified four-category decisions for frozen TaxID records.
Uses frozen upstream evidence, not fresh infection experiments. D0 is unchanged.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv, hashlib, json
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/unified_2_5'
inputs={
 'genus':'results/genus_2_4_4/01_taxid_genus_evidence.tsv',
 'tax':'results/taxonomy_2_4_3/01_taxid_classification_review.tsv',
 'vmr':'results/vmr_2_4_2/01_taxid_secondary_match.tsv',
 'family':'results/family_2_2/01_family_biological_reference.tsv'}
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as h:
  return list(csv.DictReader(h,delimiter='\t'))
def index(rows,k):
 d={r[k]:r for r in rows}
 if len(d)!=len(rows) or '' in d:raise ValueError(f'Nonunique or missing {k}')
 return d
def write(name,rows,fields=None):
 with (OUT/name).open('w',encoding='utf-8',newline='') as h:
  w=csv.DictWriter(h,fieldnames=fields or list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def totals(rows):return (len(rows),sum(int(r['sequence_n']) for r in rows),sum(int(r['association_n']) for r in rows))
def summary(rows,keys):
 d=defaultdict(list)
 for r in rows:d[tuple(r[k] for k in keys)].append(r)
 return [dict(zip(keys,k),taxid_n=len(v),sequence_n=totals(v)[1],association_n=totals(v)[2]) for k,v in sorted(d.items())]
G,T,S=(index(read(ROOT/inputs[k]),'virus_taxid') for k in ('genus','tax','vmr'))
F=index(read(ROOT/inputs['family']),'virus_family')
assert set(G)==set(T)==set(S) and totals(list(G.values()))==(5979,77512,80516)
assert len(F)==77
SAT={'Alphasatellitidae':'satellite_nucleic_acid','Tolecusatellitidae':'satellite_nucleic_acid','Tomosaviridae':'satellite_virus','Tonesaviridae':'satellite_virus'}
MICRO={'2740150','2740151','2740154','2740155'}
res=[]
for k,g in sorted(G.items(),key=lambda x:int(x[0])):
 t,s=T[k],S[k]
 assert all(g[c]==t[c]==s[c] for c in ('sequence_n','association_n'))
 assert g['original_family']==t['original_family'] and g['proposed_family']==t['proposed_family'] and g['proposed_genus']==t['proposed_genus']
 assert g['second_match_status']==s['second_match_status'] and g['second_selected_host_group']==s['second_selected_host_group']
 a=g['genus_review_action']; fam=g['proposed_family']; gen=g['proposed_genus']; orig=g['original_family']; nc_f=g['ncbi_family']; nc_g=g['ncbi_genus']; f=F.get(fam or 'UNCLASSIFIED',{}); fo=F.get(orig or 'UNCLASSIFIED',{})
 match=s['second_match_status']; group=s['second_selected_host_group']; host=s['second_selected_matched_host_source']; context=s['second_species_context_host_source']; flags=set(filter(None,s['second_review_flags'].split(';'))); action=t['classification_action']; rank=g['ncbi_rank']
 unique=match in {'unique_accession_candidate','unique_direct_name_candidate','unique_ancestor_species_candidate'}
 highrank=rank not in {'species','no rank'}
 # A corrected path may resolve the historical family/genus discrepancy, not other evidence conflicts.
 allowed={'NCBI_merged'}
 if action=='recommend_VMR_path_correction' and fam==nc_f and gen==nc_g:allowed|={'original_NCBI_genus_difference','virus_genus_different','original_NCBI_family_difference','virus_family_different'}
 stable=not (flags-allowed) and not highrank
 exact_path=unique and bool(fam) and bool(gen) and fam==s['second_candidate_family'] and gen==s['second_candidate_genus'] and fam==nc_f and (gen==nc_g or (not nc_g and t['all_sequence_accession_supported']=='TRUE'))
 p='P5'; basis='unresolved'; note='Existing evidence does not establish plant infection or sufficiently supported nonplant status.'
 entity='unresolved'; eb='No verified entity assignment.'
 urls=['https://ictv.global/vmr',fo.get('properties_url',''),fo.get('additional_reference',''),g['reference_url'],t['reference']]
 if orig in SAT and fam==orig==nc_f and k!='2161882' and (a=='satellite_entity_review' or (a=='identity_or_entity_review_first' and t['common_candidate_family']==orig)):
  entity=SAT[orig];eb='Original and NCBI family agree; unique/all competing VMR candidates do not contradict entity family (or no VMR candidate). Species conflict remains independent.'
 elif k=='2161882':
  entity='sequence_level_entity_review';eb='MF926434.1 VMR DNA-R Cofodevirus reference; no automatic TaxID-wide satellite assignment.'
 elif a=='identity_or_entity_review_first':
  entity='identity_review';eb='Identity or operational-unit issue; do not use automatic host assignment.'
 elif fam and f.get('entity_type_prior')=='virus' and fam==nc_f:
  entity='virus_lineage_supported';eb='Virus family classification supported by NCBI; not an experimental entity assay.'
 elif k in MICRO:
  entity='virus_lineage_supported';eb='Historical Microviridae, NCBI Microviricetes and proposed ICTV higher path.'
 elif unique and fam==s['second_candidate_family'] and fam==nc_f and fam not in SAT:
  entity='virus_lineage_supported';eb='VMR and NCBI support non-satellite virus family.'
 if a=='bacterial_lineage_review':
  if k in MICRO and s['ncbi_class']=='Microviricetes' and t['proposed_class']=='Microviricetes':
   p='P4';basis='historical_microvirus_bacterial_lineage';note='NCBI and ICTV higher classification and published virome study support bacteriophage lineage, not demonstrated infection of sampled plants.';urls+=['https://ictv.global/report_9th/ssDNA/Microviridae','https://doi.org/10.1186/s40793-022-00453-x']
  elif fam==nc_f and f.get('review_route')=='bacterial_lineage_prior' and f.get('ICTV_Properties_host')=='bacteria' and stable and group in {'','other_host','source_only'} and (not unique or s['second_candidate_family']==fam) and ('plants' not in context or '(S)' in context):
   p='P4';basis='concordant_bacterial_virus_lineage';note='ICTV bacterial-virus family and NCBI family agree; no positive plant-host label in available matched evidence. Specific bacterial host not inferred.'
 elif a=='identity_or_entity_review_first':pass
 elif unique and group=='plants_included' and stable and exact_path and entity in {'virus_lineage_supported','satellite_virus','satellite_nucleic_acid'}:
  p='P1';basis='VMR_documented_species_plant_host';note='Matched ICTV species/virus host category includes plants; supports plant host competence at taxon level, not each accession or recorded host association.'
 elif a=='unmatched_family_prior_review' and match=='unmatched' and stable and fam==nc_f and bool(fam) and gen==nc_g and f.get('review_route')=='plant_lineage_prior' and f.get('ICTV_Properties_host')=='plants':
  p='P2';basis='concordant_plant_family_prior';note='NCBI and original family agree; genus agrees where present (both absent allowed); ICTV family prior supports inferred plant infection, not direct evidence.'
 elif a=='unmatched_report_supported_plant_genus_prior' and match=='unmatched' and stable and fam==nc_f and gen==nc_g and bool(gen) and g['report_route']=='plant_lineage_report':
  p='P2';basis='concordant_plant_genus_prior';note='NCBI and original/proposed genus agree; ICTV report and VMR genus observations support inferred plant infection.'
 elif unique and group=='source_only' and stable and exact_path and ('plants (S)' in host or 'phytobiome (S)' in host):
  p='P3';basis='VMR_plant_or_phytobiome_source_only';note='VMR source category is plant/phytobiome, not evidence of infection.'
 # P5 includes nonplant-host labels requiring counterevidence review and uncertain taxa.
 if p=='P5' and a=='species_candidate_other_host':basis='other_host_requires_member_review';note='VMR other host label alone is not enough to exclude plant infection; check algae/protists and alternative-host evidence.'
 elif p=='P5' and a=='identity_or_entity_review_first':basis='identity_or_entity_conflict';note=t['decision_note']
 elif p=='P5' and a=='species_candidate_source_only':basis='source_only_or_conflict';note='Source label or unresolved evidence is not proof of plant infection.'
 elif p=='P5' and a=='species_candidate_plants_included':basis='plant_candidate_identity_gate_not_met';note='Positive plant-host label, but identity/path gate or conflicting evidence requires review.'
 elif p=='P5' and entity in SAT.values():basis='satellite_host_not_resolved';note='Satellite entity is supported independently; host infection support not established by present evidence.'
 elif p=='P5' and a=='unmatched_family_prior_review':basis='family_prior_identity_gate_not_met'
 elif p=='P5' and a=='bacterial_lineage_review':basis='bacterial_identity_gate_not_met'
 # Independent operational-unit risk flag; does not change evidence from host category.
 unit='review_required' if a=='identity_or_entity_review_first' or t['taxid_merge_status']!='not_merged' or 'alternative_species_candidates_present' in flags else 'original_TaxID_retained'
 if entity in SAT.values():work='satellite_scope_decision' if unit=='original_TaxID_retained' else 'satellite_identity_and_scope'
 elif unit=='review_required':work='identity_or_operational_unit_review'
 elif p=='P5':work='targeted_host_evidence_review'
 elif p=='P4':work='nonplant_joint_exclusion_candidate'
 elif p=='P3':work='plant_source_only_scope_decision'
 else:work='plant_supported_scope_candidate'
 res.append(dict(virus_taxid=k,virus_label=g['virus_label'],sequence_n=g['sequence_n'],association_n=g['association_n'],original_family=orig,original_genus=g['original_genus'],proposed_family=fam,proposed_genus=gen,ncbi_family=nc_f,ncbi_genus=nc_g,ncbi_rank=rank,second_match_status=match,VMR_host_source=host,VMR_species_context=context,second_review_flags=s['second_review_flags'],classification_action=action,genus_review_action=a,host_status=p,host_evidence_basis=basis,host_decision_note=note,entity_type=entity,entity_evidence_note=eb,operational_unit_status=unit,next_work=work,evidence_references='; '.join(dict.fromkeys(x for x in urls if x)),inclusion_decision='not_applied'))
assert totals(res)==(5979,77512,80516)
assert all(r['inclusion_decision']=='not_applied' for r in res)
# Final four-category policy, reusing the validated evidence logic above without
# writing or requiring any separate P1-P5 outputs.  Known natural host support
# is not experimental confirmation of each record.  Do not classify unknown
# plant-associated lineages as nonplant just because the family lacks plants.
A='Plant host-supported viruses'; B='Non-plant-infecting viruses'; C='Viruses with uncertain plant-host status'; D='Satellite viruses and satellite nucleic acids'
PURL='https://ictv.global/report/information/virus-properties'
VMR='https://ictv.global/vmr'
LF='https://pmc.ncbi.nlm.nih.gov/articles/PMC13501481/'
PHAGE='https://pmc.ncbi.nlm.nih.gov/articles/PMC12451611/'
# Explicit member-level rules derived from the frozen VMR and NCBI records.
# These are natural-host scope decisions, not assertions of absolute incapacity.
manual=[]
def add(ids,cat,reason,url):
 for i in ids.split(): manual.append(dict(virus_taxid=i,category=cat,reason=reason,reference=url))
add('1667364 1667366 1667368 1667376 1667378 1667380 1667382 2053078',B,'NCBI named bacterial phage, Caudoviricetes; unique VMR bacterial species candidate and concordant genus.',PHAGE+'; '+VMR)
add('2832567 2832643',B,'Concordant Stage20 and NCBI Caudoviricetes lineage; bacterial/archaeal virus class. Generic identity retained; no plant-infection counterevidence in matching results.',PHAGE)
add('12287',B,'Flock House virus: established natural invertebrate host; concordant VMR species and NCBI lineage. Experimental permissiveness is not natural host evidence.','https://ictv.global/report/chapter/nodaviridae/nodaviridae; '+VMR)
add('1795442',B,'Ofaie virus: VMR invertebrate host and concordant Alphamesonivirus classification.',PURL+'; '+VMR)
add('3411302',B,'Original study identifies virus from cultured phytopathogenic fungus Botryosphaeria dothidea ZM200473.','https://pubmed.ncbi.nlm.nih.gov/40524091/')
add('358008',B,'Aspergillus ochraceous virus: VMR fungal host and established fungal genus Gammapartitivirus. Natural host scope.','https://ictv.global/report/chapter/partitiviridae/partitiviridae/gammapartitivirus; '+VMR)
add('1279099 1279100 1568973 1629665 1629666 1629667 1826822 1945524 1964428 2600101 2755482 2755483 2755484',B,'Named fungal virus in NCBI, concordant unique VMR species with fungi as known host; no positive plant host label. Natural host evidence, not proof of inability to infect plant experimentally.',VMR)
add('310750',B,'Phytophthora alphaendornavirus 1: oomycete host outside Viridiplantae; concordant species and VMR protist host.',VMR+'; https://ictv.global/report/chapter/endornaviridae/endornaviridae')
add('338781',A,'Micromonas pusilla reovirus; experimentally characterized green-algal host within Viridiplantae.','https://ictv.global/report/chapter/sedoreoviridae/sedoreoviridae/mimoreovirus')
add('455367 3134525 2060617',A,'VMR species and NCBI identity correspond to characterized chlorophyte viruses (Pyramimonas or Tetraselmis); within Viridiplantae.','https://pmc.ncbi.nlm.nih.gov/articles/PMC11100222/; https://pmc.ncbi.nlm.nih.gov/articles/PMC11230039/')
add('756285',A,'Tetraselmis viridis virus S1, VMR accession candidate and concordant identity; green-algal host within Viridiplantae.','https://ictv.global/vmr; https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=756285')
# No automatic class-level phage rule for the three historical green-algal virus labels.
# Leave the special sequence-level conflicts to the final master generation.
M=index(manual,'virus_taxid')
assert set(M)<=set(G)
FOUT=[]
for fam,f in F.items():
 route=f['review_route']; note='No whole-family exclusion; use member-level or source-specific evidence.'; ref=f['properties_url'] or PURL
 if route=='bacterial_lineage_prior': policy='blacklist_concordant_lineage';note='Known bacterial-virus family. Check identity concordance and counterevidence before exclusion.'
 elif fam=='Microviridae':policy='historical_blacklist_verified_members';note='Historical family: four verified Microviricetes members; do not use obsolete family as current classification.';ref+='; https://doi.org/10.1186/s40793-022-00453-x'
 elif fam=='Polymycoviridae':policy='blacklist_concordant_lineage';note='Fungal virus lineage; sole input member supported by original cultured-fungus study.';ref+='; https://pubmed.ncbi.nlm.nih.gov/40524091/'
 elif fam in SAT:policy='satellite_with_identity_gate';note='Independent entity-type decision. Cofodevirus exception must not be assigned by original family alone.'
 elif fam in {'Yueviridae','Narnaviridae','Deltaflexiviridae','Gammaflexiviridae'}:policy='retain_uncertain_unless_member_evidence';note='Plant-associated or possible plant-infecting lineages must not be excluded solely by family host table; use Land Flora evidence and named member identity.';ref+='; '+LF
 elif fam in {'Peribunyaviridae','Nodaviridae','Parvoviridae','Circoviridae','Togaviridae','Mesoniviridae','Retroviridae'}:policy='nonplant_known_member_only';note='Established nonplant natural-host members may be excluded; generic/plant-associated or conflicting identities are not automatic exclusions.'
 elif route=='plant_lineage_prior':policy='plant_lineage_support';note='Plant family prior, not individual host confirmation.'
 else:policy='member_or_source_evidence'
 if fam=='Yueviridae':ref+='; https://ictv.global/report/chapter/yueviridae/yueviridae';note+=' Report includes plant-associated members and Land Flora EVE evidence.'
 if fam=='Narnaviridae':ref+='; https://pubmed.ncbi.nlm.nih.gov/38578314/';note+=' Published plant replication evidence; no whole-family exclusion.'
 if fam=='Gammaflexiviridae':ref+='; https://ictv.global/report/chapter/gammaflexiviridae/gammaflexiviridae'
 if fam=='Deltaflexiviridae':ref+='; https://ictv.global/report/chapter/deltaflexiviridae/deltaflexiviridae'
 FOUT.append({**f,'final_family_policy':policy,'policy_note':note,'policy_reference':ref})
final=[]
for r in res:
 k=r['virus_taxid']; s=S[k]; p=r['host_status']; ent=r['entity_type']; fam=r['proposed_family']; note=r['host_decision_note']; refs=r['evidence_references']; basis=r['host_evidence_basis']
 if p=='P4':cat=B
 elif k in M:
  m=M[k];cat=m['category'];note=m['reason'];refs=m['reference'];basis='targeted_member_rule'
  assert not r['second_review_flags'] and r['ncbi_rank'] in {'species','no rank'} and r['classification_action'] in {'retain_original_no_new_adoption','recommend_missing_rank_fill'},k
  if cat==B:assert s['second_selected_host_group'] in ('other_host','') and (s['second_match_status'].startswith('unique_') or k in {'3411302','2832567','2832643'}),k
 elif ent in SAT.values():cat=D;basis='supported_satellite_entity';note=r['entity_evidence_note']
 elif p in ('P1','P2'):cat=A
 elif fam=='Phycodnaviridae' and r['proposed_genus'] in {'Chlorovirus','Prasinovirus'} and r['proposed_genus']==r['ncbi_genus'] and fam==r['ncbi_family'] and not r['second_review_flags'] and s['second_match_status'].startswith('unique_') and s['second_candidate_family']==fam and s['second_candidate_genus']==r['proposed_genus'] and s['second_selected_host_group']=='other_host':
  cat=A;basis='green_algal_host_scope';note='Concordant named ICTV/NCBI chlorovirus or prasinovirus identity; known green algal hosts within original Viridiplantae scope.';refs='https://ictv.global/report_9th/dsDNA/Phycodnaviridae; '+VMR
 else:cat=C
 final.append(dict(virus_taxid=k,virus_label=r['virus_label'],sequence_n=r['sequence_n'],association_n=r['association_n'],original_family=r['original_family'],proposed_family=fam,proposed_genus=r['proposed_genus'],virus_biological_category=cat,evidence_basis=basis,decision_note=note,evidence_references=refs,entity_type=r['entity_type'],classification_action=r['classification_action'],operational_unit_status=r['operational_unit_status'],sequence_level_override_pending='YES' if k in {'1387160','2161882'} else 'NO'))
assert totals(final)==(5979,77512,80516)
assert all(x['virus_biological_category'] in (A,B,C,D) for x in final)
OUT.mkdir(parents=True,exist_ok=True)
write('01_family_policy.tsv',FOUT)
write('02_targeted_member_rules.tsv',manual)
write('03_taxid_biological_categories.tsv',final)
write('04_nonplant_exclusion_taxids.tsv',[x for x in final if x['virus_biological_category']==B])
write('05_category_summary.tsv',summary(final,['virus_biological_category']))
write('06_nonplant_family_summary.tsv',summary([x for x in final if x['virus_biological_category']==B],['original_family','evidence_basis']))
write('07_input_manifest.tsv',[dict(file=v,sha256=hashlib.sha256((ROOT/v).read_bytes()).hexdigest()) for v in inputs.values()])
print(json.dumps(summary(final,['virus_biological_category']),indent=2));print('PASS_TAXID_CATEGORY_POLICY: Land Flora and sequence-level overrides pending; no master records removed.')
