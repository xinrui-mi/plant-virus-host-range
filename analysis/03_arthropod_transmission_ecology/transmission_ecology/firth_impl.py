#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Correct Firth (Jeffreys-penalized) logistic regression in pure numpy.
- Modified score: U*(b) = X'(y-p) + 0.5 * X' diag(h_i) (1-2 p_i)
  where h_i = diag( X (X'WX)^-1 X' W ), W=diag(p(1-p)).
- Newton-Raphson with damping; converged when max|U*| < tol.
- Profile penalized likelihood CI by root-finding on penalized likelihood ratio:
  2*(pl(beta_hat) - pl(beta)) = qchisq(0.95,1), profiling nuisance params at each beta.
This is a genuine profile interval, NOT beta +/- z*SE (which is Wald).
"""
import numpy as np

CHI2_95_1 = 3.841458820694124  # qchisq(0.95,1)

def _xpx_inverse(X, W):
    # (X' W X)^-1 via cho solve; regularize only if singular
    XW = X * W[:, None]
    A = X.T @ XW
    return np.linalg.pinv(A)

def firth_fit(X, y, maxit=200, tol=1e-9, fixed=None):
    """X: n x p (includes intercept). y: 0/1. fixed: dict {col_idx: value} to hold beta fixed.
    Returns beta, penalized_loglik, max_score, converged, iters, h."""
    n, p = X.shape
    beta = np.zeros(p)
    if fixed:
        for j, v in fixed.items():
            beta[j] = v
    free = np.array([j for j in range(p) if not (fixed and j in fixed)], dtype=int)
    penll_prev = None
    converged = False
    it = 0
    for it in range(1, maxit + 1):
        eta = X @ beta
        p_i = 1.0 / (1.0 + np.exp(-np.clip(eta, -500, 500)))
        W = p_i * (1.0 - p_i)
        Ainv = _xpx_inverse(X, W)
        # hat diagonal: h_i = w_i * x_i' Ainv x_i
        xAinv = X @ Ainv              # n x p
        quad = np.einsum('ij,ij->i', xAinv, X)   # x_i' Ainv x_i
        Hdiag = np.clip(W * quad, 0, 1)
        # modified score
        U = X.T @ (y - p_i) + X.T @ (0.5 * Hdiag * (1.0 - 2.0 * p_i))
        U_free = U[free]
        max_score = np.max(np.abs(U_free)) if len(free) else 0.0
        # Newton step using observed information submatrix
        Afree = np.linalg.pinv((X[:, free] * W[:, None]).T @ X[:, free])
        step_free = Afree @ U_free
        # penalized log-likelihood for damping
        loglik = np.sum(y * np.log(np.clip(p_i, 1e-300, 1)) + (1 - y) * np.log(np.clip(1 - p_i, 1e-300, 1)))
        sign, logdet = np.linalg.slogdet((X * W[:, None]).T @ X)
        penll = loglik + 0.5 * logdet if sign > 0 else -np.inf
        # damping: halve step until penalized ll does not decrease
        damp = 1.0
        accepted = False
        for _ in range(40):
            trial = beta.copy()
            trial[free] = beta[free] + damp * step_free
            et = X @ trial
            pt = 1.0 / (1.0 + np.exp(-np.clip(et, -500, 500)))
            Wt = pt * (1 - pt)
            ll_t = np.sum(y * np.log(np.clip(pt, 1e-300, 1)) + (1 - y) * np.log(np.clip(1 - pt, 1e-300, 1)))
            sgn, ld = np.linalg.slogdet((X * Wt[:, None]).T @ X)
            pl_t = ll_t + 0.5 * ld if sgn > 0 else -np.inf
            if np.isfinite(pl_t) and (penll_prev is None or pl_t >= penll_prev - 1e-10):
                beta = trial
                penll_prev = pl_t
                accepted = True
                break
            damp *= 0.5
        if not accepted:
            break
        if max_score < tol:
            converged = True
            break
    eta = X @ beta
    p_i = 1.0 / (1.0 + np.exp(-np.clip(eta, -500, 500)))
    W = p_i * (1 - p_i)
    loglik = np.sum(y * np.log(np.clip(p_i, 1e-300, 1)) + (1 - y) * np.log(np.clip(1 - p_i, 1e-300, 1)))
    sgn, ld = np.linalg.slogdet((X * W[:, None]).T @ X)
    penll = loglik + 0.5 * ld if sgn > 0 else -np.inf
    return beta, penll, max_score, converged, it, W


def profile_ci(X, y, j, beta_hat, penll_hat, alpha=0.05, lo=-8.0, hi=8.0, ngrid=60):
    """Profile penalized likelihood CI for coefficient j, holding others re-fitted."""
    from scipy_free_root import bisect_root
    target = penll_hat - 0.5 * chi2_1_95(alpha)

    def pl_at(v):
        b, pl, ms, cv, it, W = firth_fit(X, y, fixed={j: v})
        return pl
    # lower side: scan from beta_hat downward until pl < target
    def side(direction):
        grid = beta_hat + direction * np.linspace(0, abs(hi - lo), ngrid)
        prev_v, prev_pl = beta_hat, penll_hat
        for v in grid[1:]:
            pl = pl_at(v)
            if not np.isfinite(pl) or pl < target:
                a, fa = prev_v, prev_pl - target
                b, fb = v, pl - target
                root = bisect_root(lambda t: pl_at(t) - target, a, b)
                return root
            prev_v, prev_pl = v, pl
        return np.nan
    return side(-1.0), side(+1.0)


def chi2_1_95(alpha=0.05):
    # qchisq(0.95, df=1) via normal: z^2
    z = 1.959963984540054
    return z * z
