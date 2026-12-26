"""Machine run of steps 1 and 2 of section 3 of the note on a thick polygon. Float bookkeeping test, not part of
the proof. The curve is the thick torus knot polygon of curve.py. For random rotations and shifts and side a:
  fine grid = cells a x a/2;  Stage A and Stage B of [V, Prop. 4.2] on the fine grid;  then the RULE of step 2.
Checked at the end:
  (i)   in every fine cell the legs are monotone with pairwise disjoint height ranges (P0);
  (ii)  points of different coarse passes at one height in one coarse cell are >= 2 apart and in opposite triangles;
  (iii) a coarse crossing with another pass at its height is within eps of ONE corner line (same from both columns);
  (iv)  every chord replaced an arc shorter than pi, the coarse count h is even, 2 <= h <= h0, and the knot is
        unchanged (determinant and Alexander polynomial at t = 2, from a generic projection).
usage: python3 reduce_test.py p q a positions seed"""
import sys, math
import numpy as np
p, q, a, R, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
from curve import thick_torus_knot
P, L = thick_torus_knot(p, q); n = len(P)
rng = np.random.default_rng(seed + 1000)
eps = a - math.sqrt(4 - a * a); TOL = 1e-10

# ---------------------------------------------------------------- knot invariant
def bareiss(M):
    M = [row[:] for row in M]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0: M[k], M[i] = M[i], M[k]; sign = -sign; break
            else: return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n): M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1] if n else 1
def invariant(X, r):
    Qm, _ = np.linalg.qr(r.normal(size=(3, 3))); Y = X @ Qm; N = len(Y); Y1 = np.roll(Y, -1, 0)
    A = Y[:, :2]; D = Y1[:, :2] - A; cr = []
    for i0 in range(0, N, 400):
        I = np.arange(i0, min(N, i0 + 400))
        d1 = D[I][:, None, :]; d2 = D[None, :, :]; w = A[None, :, :] - A[I][:, None, :]
        den = d1[..., 0] * d2[..., 1] - d1[..., 1] * d2[..., 0]
        with np.errstate(divide='ignore', invalid='ignore'):
            tt = (w[..., 0] * d2[..., 1] - w[..., 1] * d2[..., 0]) / den
            uu = (w[..., 0] * d1[..., 1] - w[..., 1] * d1[..., 0]) / den
        ok = (tt > 0) & (tt < 1) & (uu > 0) & (uu < 1)
        ii, jj = np.nonzero(ok)
        for x, j in zip(ii, jj):
            i = I[x]
            if j <= i or j == i + 1 or (i == 0 and j == N - 1): continue
            zi = Y[i, 2] + tt[x, j] * (Y1[i, 2] - Y[i, 2]); zj = Y[j, 2] + uu[x, j] * (Y1[j, 2] - Y[j, 2])
            o, u = ((i, tt[x, j]), (j, uu[x, j])) if zi > zj else ((j, uu[x, j]), (i, tt[x, j]))
            cr.append((u[0] + u[1], o[0] + o[1], D[o[0]], D[u[0]]))
    m = len(cr)
    if m < 2: return (1, 1)
    cr.sort(key=lambda c: c[0]); und = [c[0] for c in cr]; out = []
    for t in (-1, 2):
        M = [[0] * m for _ in range(m)]
        for k, (pu, po, do, du) in enumerate(cr):
            ov = sum(1 for x in und if x < po) % m           # arc k runs from under crossing k-1 to under crossing k
            cin, cout = k, (k + 1) % m
            left, right = (cout, cin) if do[0] * du[1] - do[1] * du[0] > 0 else (cin, cout)
            M[k][ov] += 1 - t; M[k][left] += t; M[k][right] += -1
        d = abs(bareiss([row[:-1] for row in M[:-1]]))
        if t == 2:
            while d and d % 2 == 0: d //= 2
        out.append(d)
    return tuple(out)

# ---------------------------------------------------------------- the curve as a cyclic list of nodes
class Curve:
    def __init__(s, X, t):
        d = np.linalg.norm(np.roll(X, -1, 0) - X, axis=1)
        s.X = X.copy(); s.S = np.r_[0, np.cumsum(d)[:-1]]; s.L = d.sum(); s.t = t
        s.tag = np.zeros(len(X), int)                      # 0 inner, 1 on a wall x = const, 2 on a wall y = const (fine)
        s.maxarc = 0.0; s.bad = []
        s.walls()
    def u(s, ax):                                          # grid coordinate; exact integers at tagged nodes
        sp = a if ax == 0 else a / 2
        v = (s.X[:, ax] - s.t[ax]) / sp
        on = s.tag == ax + 1
        v[on] = np.round(v[on]); return v
    def walls(s):                                          # put a node at every crossing of an edge with a fine wall
        while True:
            N = len(s.X); ins = []
            for ax in (0, 1):
                v = s.u(ax); v1 = np.roll(v, -1)
                lo = np.minimum(v, v1); hi = np.maximum(v, v1)
                m = np.floor(lo) + 1
                for i in np.nonzero(m < hi - 1e-12)[0]:
                    ins.append((i, (m[i] - v[i]) / (v1[i] - v[i]), ax + 1))
            if not ins: break
            ins.sort(key=lambda c: (c[0], c[1])); i, f, tg = ins[0]
            # one at a time per edge (edges are short); collect one insertion per distinct edge
            done = set(); todo = []
            for (i, f, tg) in ins:
                if i in done: continue
                done.add(i); todo.append((i, f, tg))
            for (i, f, tg) in sorted(todo, reverse=True): s.insert(i, f, tg)
    def insert(s, i, f, tg=0):
        N = len(s.X); j = (i + 1) % N
        Sj = s.S[j] if j > i else s.S[j] + s.L
        x = s.X[i] + f * (s.X[j] - s.X[i]); sv = (s.S[i] + f * (Sj - s.S[i])) % s.L
        s.X = np.insert(s.X, i + 1, x, axis=0); s.S = np.insert(s.S, i + 1, sv); s.tag = np.insert(s.tag, i + 1, tg)
        return i + 1
    def cells(s):                                          # fine cell of every edge (by its midpoint)
        Mx = (s.X + np.roll(s.X, -1, 0)) / 2
        return np.c_[np.floor((Mx[:, 0] - s.t[0]) / a), np.floor((Mx[:, 1] - s.t[1]) / (a / 2))].astype(int)
    def pieces(s, coarse):                                 # legs (fine) or passes (coarse): lists of node indices
        c = s.cells()
        if coarse: c = np.c_[c[:, 0], c[:, 1] // 2]
        N = len(s.X); prev = np.roll(c, 1, 0)
        cut = np.nonzero((c != prev).any(axis=1))[0]       # node k is a crossing if the edges before and after differ
        out = []
        if len(cut) == 0: return [(list(range(N)) + [0], tuple(c[0]))], 0
        for x, k in enumerate(cut):
            k2 = cut[(x + 1) % len(cut)]
            idx = list(range(k, k2 + 1)) if k2 > k else list(range(k, N)) + list(range(0, k2 + 1))
            out.append((idx, tuple(c[k])))
        return out, len(cut)
    def chord(s, pa, pb):                                  # points (i, f): f = 0 means node i, else on edge i -> i+1
        pts = sorted([pa, pb], key=lambda c: (c[0], c[1]), reverse=True); ids = {}
        for (i, f) in pts:
            if f > 0:
                k = s.insert(i, f)
                for key in list(ids): ids[key] += 1 if ids[key] > i else 0
                ids[(i, f)] = k
            else: ids[(i, f)] = i
        ia, ib = ids[pa], ids[pb]
        if ia == ib: return
        dist = float(np.linalg.norm(s.X[ia] - s.X[ib]))
        d = (s.S[ib] - s.S[ia]) % s.L
        if d > s.L / 2: ia, ib = ib, ia; d = s.L - d
        s.maxarc = max(s.maxarc, d)
        if d >= math.pi: s.bad.append(('arc', d, dist))
        N = len(s.X); kill = list(range(ia + 1, ib)) if ib > ia else list(range(ia + 1, N)) + list(range(0, ib))
        s.X = np.delete(s.X, kill, axis=0); s.S = np.delete(s.S, kill); s.tag = np.delete(s.tag, kill)
        s.walls()
    def at_height(s, idx, z):                              # points of a piece at height z
        Z = s.X[idx, 2]; out = []
        for k in range(len(idx) - 1):
            if abs(Z[k] - z) <= TOL: out.append((idx[k], 0.0))
            elif (Z[k] - z) * (Z[k + 1] - z) < 0 and abs(Z[k + 1] - z) > TOL: out.append((idx[k], (z - Z[k]) / (Z[k + 1] - Z[k])))
        if abs(Z[-1] - z) <= TOL: out.append((idx[-1], 0.0))
        return out
    def pos(s, pt):
        i, f = pt; j = (i + 1) % len(s.X); return s.X[i] + f * (s.X[j] - s.X[i])

def stage_a(c):
    n = 0
    while True:
        legs, _ = c.pieces(False); by = {}
        for idx, cell in legs: by.setdefault(cell, []).append(idx)
        hit = None
        for cell, ls in by.items():
            rg = [(c.X[i, 2].min(), c.X[i, 2].max()) for i in ls]
            for x in range(len(ls)):
                for y in range(x + 1, len(ls)):
                    lo = max(rg[x][0], rg[y][0]); hi = min(rg[x][1], rg[y][1])
                    if hi - lo > 1e-9: hit = (ls[x], ls[y], lo + (hi - lo) * rng.uniform(0.3, 0.7)); break
                if hit: break
            if hit: break
        if not hit: return n
        pa = c.at_height(hit[0], hit[2])[0]; pb = c.at_height(hit[1], hit[2])[0]
        c.chord(pa, pb); n += 1
def stage_b(c):
    n = 0
    while True:
        legs, _ = c.pieces(False); did = False
        for idx, cell in legs:
            if c.X[idx[0], 2] > c.X[idx[-1], 2]: idx = idx[::-1]; rev = True
            else: rev = False
            z = c.X[idx, 2]; m = len(idx)
            def pt(k, lev):                                # point at level lev on the oriented edge k -> k+1
                if abs(z[k + 1] - lev) <= TOL: return (idx[k + 1], 0.0)
                if abs(z[k] - lev) <= TOL: return (idx[k], 0.0)
                f = (lev - z[k]) / (z[k + 1] - z[k])
                return (idx[k], f) if not rev else (idx[k + 1], 1 - f)
            if z.min() < z[0] - 1e-9:                      # the leg dips below its start: chord from the start
                k = max(k for k in range(m - 1) if z[k] <= z[0] < z[k + 1] or (z[k] < z[0] <= z[k + 1]))
                c.chord((idx[0], 0.0), pt(k, z[0])); did = True; n += 1; break
            dn = [k for k in range(m - 1) if z[k + 1] < z[k] - 1e-9]
            if not dn: continue
            k = dn[0]; j = k + 1
            while j + 1 < m and z[j + 1] <= z[j]: j += 1
            mu = z[j]
            i = max(i for i in range(k) if z[i] < mu <= z[i + 1] or abs(z[i] - mu) <= TOL)
            c.chord(pt(i, mu) if abs(z[i] - mu) > TOL else (idx[i], 0.0), (idx[j], 0.0)); did = True; n += 1; break
        if not did: return n
def pass_pairs(c):
    ps, h = c.pieces(True); by = {}
    for idx, cell in ps: by.setdefault(cell, []).append(idx)
    for cell, ls in by.items():
        for x in range(len(ls)):
            for y in range(x + 1, len(ls)):
                zx = c.X[ls[x], 2]; zy = c.X[ls[y], 2]
                lo = max(zx.min(), zy.min()); hi = min(zx.max(), zy.max())
                if hi >= lo - TOL: yield cell, ls[x], ls[y], lo, hi
def heights(c, s1, s2, lo, hi, k):
    zs = set(np.linspace(lo, hi, k).tolist())
    for idx in (s1, s2):
        z = c.X[idx, 2]; zs.update(z[(z >= lo - TOL) & (z <= hi + TOL)].tolist())
    return sorted(zs)
def rule(c):
    n = 0
    while True:
        hit = None
        for cell, s1, s2, lo, hi in pass_pairs(c):
            for z in heights(c, s1, s2, lo, hi, 60):
                A = c.at_height(s1, z); B = c.at_height(s2, z)
                for pa in A:
                    for pb in B:
                        if np.linalg.norm(c.pos(pa) - c.pos(pb)) < 2 - 1e-9: hit = (pa, pb); break
                    if hit: break
                if hit: break
            if hit: break
        if not hit: return n
        c.chord(*hit); n += 1
def corner(c, cell, pt):                                   # corner (0..3) whose triangle T_X holds pt, else -1
    x = pt[0] - c.t[0] - a * cell[0]; y = pt[1] - c.t[1] - a * cell[1]
    for k, (dx, dy) in enumerate(((x, y), (a - x, y), (a - x, a - y), (x, a - y))):
        if dx >= -1e-7 and dy >= -1e-7 and dx + dy <= eps + 1e-7: return k
    return -1
def check(c):
    v = {'P0': 0, 'near': 0, 'tri': 0, 'assign': 0}; npairs = 0; nlev = 0; mind = 9.0
    legs, _ = c.pieces(False); by = {}
    for idx, cell in legs:
        z = c.X[idx, 2]; dz = np.diff(z)
        if not ((dz >= -1e-9).all() or (dz <= 1e-9).all()): v['P0'] += 1
        by.setdefault(cell, []).append((z.min(), z.max()))
    for cell, rg in by.items():
        rg.sort()
        for x in range(len(rg) - 1):
            if rg[x + 1][0] < rg[x][1] - 1e-9: v['P0'] += 1
    assigned = {}
    for cell, s1, s2, lo, hi in pass_pairs(c):
        npairs += 1; cs = set()
        for z in heights(c, s1, s2, lo, hi, 200):
            A = [c.pos(x) for x in c.at_height(s1, z)]; B = [c.pos(x) for x in c.at_height(s2, z)]
            for pa in A:
                for pb in B:
                    nlev += 1; d = float(np.linalg.norm(pa - pb)); mind = min(mind, d)
                    if d < 2 - 1e-7: v['near'] += 1
                    ka, kb = corner(c, cell, pa), corner(c, cell, pb)
                    if ka < 0 or kb < 0 or (ka - kb) % 4 != 2: v['tri'] += 1
                    cs.add(ka)
        if len(cs) > 1: v['tri'] += 1
        for s, o in ((s1, s2), (s2, s1)):                  # wall ends with the other pass present at their height
            for e in (s[0], s[-1]):
                z = c.X[e, 2]
                if c.at_height(o, z):
                    k = corner(c, cell, c.X[e])
                    if k < 0: v['assign'] += 1; continue
                    cx = c.t[0] + a * (cell[0] + (1 if k in (1, 2) else 0)); cy = c.t[1] + a * (cell[1] + (1 if k in (2, 3) else 0))
                    key = (round(c.S[e], 9),); line = (round(cx, 6), round(cy, 6))
                    if assigned.setdefault(key, line) != line: v['assign'] += 1
    return v, npairs, nlev, mind, len(assigned)

tot = {'P0': 0, 'near': 0, 'tri': 0, 'assign': 0, 'arc': 0, 'knot': 0, 'count': 0}
base = invariant(P, np.random.default_rng(7)); rows = []
print('reference invariant (determinant, odd part of Alexander at 2): %s; eps = %.4f' % (base, eps))
for r in range(R):
    Qm, _ = np.linalg.qr(rng.normal(size=(3, 3))); t = rng.random(2) * a
    c = Curve(P @ Qm, t); h0 = c.pieces(True)[1]
    na = stage_a(c); nb = stage_b(c); h1 = c.pieces(True)[1]
    nr = rule(c); h2 = c.pieces(True)[1]
    v, npairs, nlev, mind, nas = check(c); inv = invariant(c.X, np.random.default_rng(100 + r))
    tot['arc'] += len(c.bad); tot['knot'] += inv != base; tot['count'] += not (2 <= h2 <= h1 <= h0 and h2 % 2 == 0)
    for k in v: tot[k] += v[k]
    rows.append((h0, h1, h2, na, nb, nr, npairs, nlev, nas, c.maxarc, mind))
    if r < 5 or inv != base or sum(v.values()) or c.bad:
        print('position %d: h0 %d, after step 1 %d, after step 2 %d; chords A %d, B %d, rule %d; pass pairs %d (levels %d, assigned crossings %d), longest replaced arc %.3f, least distance %.4f; violations %s; invariant %s' % (r, h0, h1, h2, na, nb, nr, npairs, nlev, nas, c.maxarc, mind, v, inv))
rows = np.array(rows, float)
print('T(%d,%d), L = %.2f, a = %.4f, %d positions: mean h0 %.2f (L/a = %.2f), mean h after step 1 %.2f, after step 2 %.2f, least final h %d' % (p, q, L, a, R, rows[:, 0].mean(), L / a, rows[:, 1].mean(), rows[:, 2].mean(), rows[:, 2].min()))
print('chords per position: stage A %.2f, stage B %.2f, rule %.2f; pass pairs with common heights %.2f, assigned crossings %.2f; longest replaced arc %.3f (pi = 3.1416); least distance between different passes %.4f' % (rows[:, 3].mean(), rows[:, 4].mean(), rows[:, 5].mean(), rows[:, 6].mean(), rows[:, 8].mean(), rows[:, 9].max(), rows[:, 10].min()))
print('violations in total:', tot)
