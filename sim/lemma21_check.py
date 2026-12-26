"""Random test of Lemma 2.1 of the note. Float; not part of the proof.
For sides a in (sqrt 2, 4/sqrt 5): pairs of points of the cell Q = [0,a]^2 at distance >= 2 must lie in opposite
corner triangles T_X, T_X' with legs eps = a - sqrt(4 - a^2); eps < a/2; no three points pairwise >= 2 apart.
usage: python3 lemma21_check.py [samples]"""
import sys, math
import numpy as np
N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000000
rng = np.random.default_rng(1)
def corner(pts, a, eps):                                   # index of the corner triangle holding each point, else -1
    x, y = pts[:, 0], pts[:, 1]; out = -np.ones(len(pts), int)
    for k, (dx, dy) in enumerate(((x, y), (a - x, y), (a - x, a - y), (x, a - y))):
        out[(dx + dy <= eps + 1e-12)] = k
    return out
for a in (1.42, 1.5, 1.6, 1.7, 1.75, 1.78, 1.7888):
    eps = a - math.sqrt(4 - a * a)
    # sample near opposite corners (far pairs are rare for uniform points)
    P1 = rng.random((N, 2)) * min(1.0, 1.5 * eps + 0.05); P2 = a - rng.random((N, 2)) * min(1.0, 1.5 * eps + 0.05)
    flip = rng.random(N) < 0.5; P1[flip, 0] = a - P1[flip, 0]; P2[flip, 0] = a - P2[flip, 0]
    far = np.linalg.norm(P1 - P2, axis=1) >= 2
    c1 = corner(P1[far], a, eps); c2 = corner(P2[far], a, eps)
    bad = int(((c1 < 0) | (c2 < 0) | ((c1 - c2) % 4 != 2)).sum())
    # three pairwise far points: third point uniform in the cell, against the far pairs found
    F1, F2 = P1[far][:20000], P2[far][:20000]; tri = 0
    for _ in range(20):
        T = rng.random((len(F1), 2)) * a
        tri += int(((np.linalg.norm(T - F1, axis=1) >= 2) & (np.linalg.norm(T - F2, axis=1) >= 2)).sum())
    print('a = %.4f: eps = %.4f (a/2 = %.4f), far pairs %d, not in opposite triangles %d, third far points %d' % (a, eps, a / 2, int(far.sum()), bad, tri))
