#!/usr/bin/env python3
# -*- coding: utf-8 -*-
def bisect_root(f, a, b, tol=1e-8, maxit=200):
    """Bisection root of f on [a,b] where f(a) and f(b) bracket zero (opposite signs)."""
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        # try to extend bracket a bit
        return float('nan')
    for _ in range(maxit):
        m = 0.5 * (a + b)
        fm = f(m)
        if abs(b - a) < tol or fm == 0.0:
            return m
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)
