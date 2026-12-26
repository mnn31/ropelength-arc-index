"""Thick polygon of a torus knot T(p,q): a torus knot curve scaled until its curvature is at most 1 and points at
arc distance >= pi are at least 2 apart (checked on the polygon), then scaled by 1.0005. Used by reduce_test.py.
Float; not part of the proof."""
import math
import numpy as np
def thick_torus_knot(p, q, n=3000):
    def knot(rmaj, rmin):
        t = np.linspace(0, 2 * np.pi, n, endpoint=False)
        return np.c_[(rmaj + rmin * np.cos(q * t)) * np.cos(p * t), (rmaj + rmin * np.cos(q * t)) * np.sin(p * t), rmin * np.sin(q * t)]
    def thick(P):
        d = np.roll(P, -1, 0) - P; ds = np.linalg.norm(d, axis=1); T = d / ds[:, None]; L = ds.sum()
        kap = (np.linalg.norm(np.roll(T, -1, 0) - T, axis=1) / ds).max()
        s = np.cumsum(ds) - ds[0]; idx = np.arange(0, n, 3); D = np.linalg.norm(P[idx, None] - P[None, idx], axis=2)
        arc = np.abs(s[idx, None] - s[None, idx]); arc = np.minimum(arc, L - arc)
        return kap, D, arc, L
    best = None
    for rmin in np.linspace(0.5, 3, 26):                       # choose the shape with least length after scaling
        P = knot(2.0 * rmin + 1.0, rmin) if p == 2 else knot(2.5 * rmin, rmin)
        lam = 1.0
        for _ in range(40):                                    # scale until thick
            kap, D, arc, L = thick(P * lam)
            need = max(kap, (2 / D[arc >= math.pi].min()) if (arc >= math.pi).any() else 0)
            if abs(need - 1) < 1e-4: break
            lam *= need
        if best is None or L < best[0]: best = (L, P * lam, rmin)
    L, P, rmin = best; kap, D, arc, L = thick(P)
    print('T(%d,%d): length %.2f after scaling (minor radius parameter %.2f), max curvature %.3f, least far distance %.3f' % (p, q, L, rmin, kap, D[arc >= math.pi].min()))
    return P * 1.0005, L * 1.0005
