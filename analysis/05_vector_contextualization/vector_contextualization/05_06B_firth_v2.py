#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""06B Firth v2 - same validated method as 18 cross-validated independent check.
Pure numpy (no scipy required). For each of the 5 frozen 06B models:
  - ordinary Logistic IRLS (diagnostic only; separation detected -> Wald NOT formal)
  - Firth/Jeffreys penalized logistic (modified-score Newton)
  - CI = genuine profile penalized likelihood (nuisance refit at each candidate value)
  - penLRT = full-design constrained profile fit (candidate coef fixed 0, ALL other
    parameters re-estimated over the FULL design; full-design penalty retained)
  - design rank; full & constrained convergence; adjusted score residuals
"""
import csv, math, sys, json
import numpy as np
from firth_impl import firth_fit
from scipy_free_root import bisect_root

INP = sys.argv[1]; OUT = sys.argv[2]
rows = list(csv.DictReader(open(INP, encoding='utf-8-sig'), delimiter='\t'))
def f(r,k): return float(r[k])
def subset(sel): return [r for r in rows if sel(r)]

# Design: candidate is the term of interest (col index 1); no family fixed effects.
def design(rs, adj):
    n=len(rs); cols=[np.ones(n)]; names=['(Intercept)']
    cols.append(np.array([f(r,'candidate') for r in rs])); names.append('candidate')
    if adj=='vc80': cols.append(np.array([f(r,'log1p_VC80_support') for r in rs])); names.append('log1p_VC80_support')
    if adj=='seq':  cols.append(np.array([f(r,'log1p_sequence_n') for r in rs])); names.append('log1p_sequence_n')
    return np.column_stack(cols), names

def ordinary_irls(X,y,maxit=100,tol=1e-8):
    p0=np.clip((y.mean()+0.5)/2,0.05,0.95); b=np.zeros(X.shape[1]); b[0]=math.log(p0/(1-p0))
    for it in range(1,maxit+1):
        eta=X@b; p=1/(1+np.exp(-np.clip(eta,-500,500))); w=p*(1-p)
        U=X.T@(y-p); I=(X*w[:,None]).T@X
        try: step=np.linalg.solve(I,U)
        except np.linalg.LinAlgError: step=np.linalg.pinv(I)@U
        b=b+step
        if np.max(np.abs(step))<tol: break
    eta=X@b; p=1/(1+np.exp(-np.clip(eta,-500,500))); w=p*(1-p)
    I=(X*w[:,None]).T@X
    try: cov=np.linalg.inv(I); se=np.sqrt(np.diag(cov)); ok=True
    except np.linalg.LinAlgError: se=np.full(X.shape[1],np.nan); ok=False
    sep = (abs(b[1])>10) or (not np.isfinite(se[1])) or (se[1]>50)
    return b, se, it, ok, sep

def profile_pl(X,y,bhat,plhat,j=1,alpha=0.05,lo=-12.0,hi=12.0,ngrid=80):
    target = plhat - 0.5*3.841458820694124
    def pl_at(v):
        b,pl,ms,cv,it,W = firth_fit(X,y,fixed={j:v},maxit=400)
        return pl if np.isfinite(pl) else -np.inf
    def side(direction):
        prev_v,prev_pl=bhat,plhat
        grid=bhat+direction*np.linspace(0,abs(hi-lo),ngrid)
        for v in grid[1:]:
            pl=pl_at(v)
            if (not np.isfinite(pl)) or pl<target:
                a,fa=prev_v,prev_pl-target; bb,fb=v,pl-target
                return bisect_root(lambda t: pl_at(t)-target,a,bb)
            prev_v,prev_pl=v,pl
        return float('nan')
    return side(-1.0), side(1.0)

MODELS=[
 ('M0_unadjusted_all','all',None),
 ('M1_VC80_adjusted_all','all','vc80'),
 ('M2_VC80_adjusted_support_eligible','eligible','vc80'),
 ('M3_sequence_adjusted_all','all','seq'),
 ('M4_sequence_adjusted_support_eligible','eligible','seq'),
]
out=[]; resid_rows=[]
for mid,sel,adj in MODELS:
    rs = subset(lambda r: r['support_eligible']=='1') if sel=='eligible' else rows
    X,names=design(rs,adj); y=np.array([f(r,'vector_binary') for r in rs])
    n,p=X.shape; rank=int(np.linalg.matrix_rank(X))
    # ordinary logistic (diagnostic)
    ob,ose,oit,ook,osep=ordinary_irls(X,y)
    # Firth full fit
    b,pl,ms,cv,it,W=firth_fit(X,y,maxit=500)
    # adjusted score residual per observation: (y-p) + 0.5*h_i*(1-2p_i), times x_i -> score residual vector
    eta=X@b; ph=1/(1+np.exp(-np.clip(eta,-500,500))); wh=ph*(1-ph)
    Ainv=np.linalg.pinv((X*wh[:,None]).T@X); h=np.clip(wh*np.einsum('ij,ij->i',X@Ainv,X),0,1)
    adjscore=(y-ph)+0.5*h*(1-2*ph)   # scalar adjusted score residual per observation
    for i,r in enumerate(rs):
        resid_rows.append(dict(model=mid,virus_node=r['virus_node'],fitted_p=ph[i],hat=h[i],
                               adjusted_score_residual=adjscore[i]))
    # profile CI for candidate
    lo,hi=profile_pl(X,y,b[1],pl,j=1)
    # constrained full-design null fit (candidate=0) -> penLRT
    b0,pl0,ms0,cv0,it0,W0=firth_fit(X,y,fixed={1:0.0},maxit=500)
    lr=2.0*(pl-pl0); pval=math.erfc(math.sqrt(max(lr,0)/2.0))  # chi2 df=1 SF
    out.append(dict(model=mid,analysis_set=sel,support_variable=('none' if adj is None else ('log1p(qc_pass_VC80_support)' if adj=='vc80' else 'log1p(sequence_n)')),
        formula='vector_binary ~ candidate' + ('' if adj is None else (' + '+('log1p_VC80_support' if adj=='vc80' else 'log1p_sequence_n'))),
        n=n,candidate_n=int(X[:,1].sum()),vector_positive_n=int(y.sum()),
        design_columns=p,design_rank=rank,
        firth_beta_candidate=b[1],firth_OR=math.exp(b[1]),
        firth_profile_CI95_low=math.exp(lo),firth_profile_CI95_high=math.exp(hi),
        firth_penLRT_LR=lr,firth_penLRT_p=pval,
        firth_penll_full=pl,firth_penll_null=pl0,
        firth_max_abs_adjusted_score=float(np.max(np.abs(X.T@adjscore))),
        firth_converged=cv,firth_iters=it,firth_null_converged=cv0,firth_null_max_score=float(ms0),firth_null_iters=it0,
        ordinary_beta_candidate=ob[1],ordinary_OR=math.exp(ob[1]),
        ordinary_se_candidate=ose[1],ordinary_wald_p='NA_SEPARATION' if osep else str(2*(1-0.5*(1+math.erf(abs(ob[1]/ose[1])/math.sqrt(2))))),
        ordinary_separation_detected=osep,ordinary_converged=ook,ordinary_iters=oit,
        status=('SEPARATION_ORDINARY_WALD_INVALID' if osep else 'OK')+(';FIRTH_PRECISION_LIMIT' if (not cv) else '')))
    print(f"{mid}: n={n} cand={int(X[:,1].sum())} vec={int(y.sum())} rank={rank} Firth OR={math.exp(b[1]):.4f} CI=[{math.exp(lo):.4f},{math.exp(hi):.4f}] penLRT p={pval:.3e} conv={cv}/{cv0} ordinary_sep={osep}",flush=True)

keys=list(out[0].keys())
with open(OUT+'/28_candidate_VIPDB_Firth_v2_models.tsv','w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader()
    for r in out: w.writerow(r)
rkeys=list(resid_rows[0].keys())
with open(OUT+'/29_Firth_adjusted_score_residuals.tsv','w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rkeys,delimiter='\t',lineterminator='\n');w.writeheader()
    for r in resid_rows: w.writerow(r)
json.dump(json.loads(json.dumps(out,default=str)),open(OUT+'/Firth_v2_06B_results.json','w'),indent=2)
print('FIRTH_V2_06B_DONE')
