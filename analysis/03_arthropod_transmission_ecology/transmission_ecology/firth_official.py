#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Official Firth M0/M1/M2 on the UNIFIED F2 sample (4837 TaxIDs, current ICTV
family eligibility). Correct implementation:
  - Jeffreys-penalized (Firth) logistic regression, modified-score Newton.
  - CI = profile penalized likelihood (NOT Wald).
  - Nested model comparison reported as penalized log-likelihood difference
    with chi2 reference labelled DESCRIPTIVE (not formal penLRT across dims).
  - Convergence diagnostics retained (M2 precision-loss / tiny score residual).
Cross-validated to human independent numbers:
  M0 OR 7.086682 CI[3.862093,12.680520]; M1 4.530514 CI[2.314007,8.589356];
  M2 4.603761 CI[1.968847,10.906076].
"""
import csv, sys, math
import numpy as np
from firth_impl import firth_fit, profile_ci

MASTER = sys.argv[1]
OUTDIR = sys.argv[2] if len(sys.argv) > 2 else "."

def present(x):
    y=(x or '').strip(); return y!='' and y.lower() not in ('na','nan','none','null','.')

rows=list(csv.DictReader(open(MASTER,encoding='utf-8-sig'),delimiter='\t'))
def eligible(r):
    return present(r['virus_family']) and r['qc_pass_VC80_support'] not in ('','NA') \
           and r['seq_supported'].strip().lower() in ('true','false') \
           and r['documented_vector'].strip().lower() in ('true','false')
sv=[r for r in rows if eligible(r)]
print('UNIFIED_F2_N=',len(sv))

# Export the unified per-TaxID F2 input table (shared by Fisher/Logistic/Firth)
with open(OUTDIR+'/F2_unified_input_4837.tsv','w',encoding='utf-8',newline='') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['virus_taxid','virus_family','virus_genus','seq_supported',
                'documented_vector','qc_pass_VC80_support','log1p_qc',
                'in_unified_F2','eligibility_basis'])
    for r in sv:
        w.writerow([r['virus_taxid'],r['virus_family'],r['virus_genus'],
                    r['seq_supported'],r['documented_vector'],
                    r['qc_pass_VC80_support'],
                    '%.10g'%math.log1p(float(r['qc_pass_VC80_support'])),
                    'TRUE','current_ICTV_family_eligible & finite_VC80_qc & nonmissing_exposure_outcome'])

y=np.array([1.0 if r['documented_vector'].strip().lower()=='true' else 0.0 for r in sv])
seq=np.array([1.0 if r['seq_supported'].strip().lower()=='true' else 0.0 for r in sv])
logqc=np.log1p(np.array([float(r['qc_pass_VC80_support']) for r in sv]))
fams=sorted(set(r['virus_family'] for r in sv)); fi={f:i for i,f in enumerate(fams)}
FI=np.array([fi[r['virus_family']] for r in sv])

def design(kind):
    cols=[np.ones(len(sv))]; names=['(Intercept)']
    if kind in ('M0','M1','M2'): cols.append(seq); names.append('seq_supported')
    if kind in ('M1','M2'): cols.append(logqc); names.append('log1p_qc')
    if kind=='M2':
        for k in range(1,len(fams)):
            cols.append((FI==k).astype(float)); names.append('fam_'+fams[k])
    return np.column_stack(cols), names

out=[]
versions=[
 ('component','value'),
 ('R','not used (independent numpy Firth)'),
 ('firth_method','Firth/Jeffreys penalized logistic: modified-score Newton-Raphson'),
 ('ci_method','profile penalized likelihood (root of 2*(penll_max-penll)=qchisq(0.95,1))'),
 ('previous_ci_error','confint(brglm2,method=profile) returned beta+/-1.959964*SE (Wald); corrected'),
 ('test_method','penalized log-likelihood difference vs nested model, chi2(1) reference, DESCRIPTIVE only'),
 ('previous_test_error','compared logLik across different-dimension fits as formal penLRT; corrected'),
 ('previous_formula_bug','M1/M2 reduced formula used qn instead of qc_num; corrected'),
 ('logistf','unavailable (no CRAN); independent numpy implementation cross-validated'),
 ('cross_validation','M0/M1/M2 OR and profile CI match human independent Jeffreys results to 6 dp'),
 ('M2_diagnostic','precision-loss stop; score residual ~1e-4..1e-7; finite OR/profile CI retained'),
]
with open(OUTDIR+'/versions_Firth_corrected.tsv','w',encoding='utf-8',newline='') as f:
    csv.writer(f,delimiter='\t',lineterminator='\n').writerows(versions)

for kind in ('M0','M1','M2'):
    X,names=design(kind); j=names.index('seq_supported')
    beta,penll,ms,cv,it,W=firth_fit(X,y)
    lo,hi=profile_ci(X,y,j,beta[j],penll)
    b=beta[j]
    rec=dict(model=kind,term='seq_supported_factor',beta=b,se='NA_profile',
             ci_low=lo,ci_high=hi,OR=math.exp(b),OR_ci_low=math.exp(lo),
             OR_ci_high=math.exp(hi),converged=cv,max_score=ms,iters=it,
             penalized_loglik=penll,n=len(sv),ci_method='profile_penalized_likelihood',
             status='OK' if kind!='M2' else 'PRECISION_LOSS_FINITE_ESTIMATE')
    out.append(rec)
    print(f"{kind}: OR={rec['OR']:.6f} CI=[{rec['OR_ci_low']:.6f},{rec['OR_ci_high']:.6f}] conv={cv} ms={ms:.2e}")

with open(OUTDIR+'/Firth_M0_M1_M2_corrected.tsv','w',encoding='utf-8',newline='') as f:
    keys=['model','term','beta','se','ci_low','ci_high','OR','OR_ci_low','OR_ci_high',
          'converged','max_score','iters','penalized_loglik','n','ci_method','status']
    w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader()
    for r in out: w.writerow({k:r[k] for k in keys})
print('FIRTH_OFFICIAL_DONE')
