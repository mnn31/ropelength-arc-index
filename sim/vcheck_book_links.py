"""Float test of steps 3 and 4 of [V, Prop. 5.1] for LINKS (section 7.3 of LINKS.md). Not part of any proof.
A random FLAT FORM with several components is built: each component is a closed walk through the cells of a
square grid; in every cell each pass is a straight level segment at its own height (all heights distinct) inside
the shrunk cell; each wall crossing sits at its own place on its wall, with a connector over a short plan segment
perpendicular to the wall. Its link invariants are compared with those of the arc presentation read off as in
section 7.3 (pages = wall crossings in their cyclic order around the disc D_A; binding = black passes by height
going up, then white passes by height going down). Invariants, from a random projection: the linking numbers of
all pairs of components (with the orientation of the walks), the determinant, and the odd part of the one
variable Alexander polynomial at 2.
usage: python3 vcheck_book_links.py M "h1,h2,..." trials seed [control]      (h_i = passes of component i)
control = 'up' takes the white passes by height going UP, control = 'row' orders the pages by cell row."""
import sys, math
import numpy as np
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
def invariant(polys, r):
    """polys: list of closed polygons (arrays of vertices). Returns (linking numbers, determinant, odd part at 2)."""
    Qm, _ = np.linalg.qr(r.normal(size=(3, 3)))
    Y = np.concatenate([X @ Qm for X in polys]); comp = np.concatenate([[c] * len(X) for c, X in enumerate(polys)])
    start = np.cumsum([0] + [len(X) for X in polys]); N = len(Y)
    nxt = np.arange(N) + 1
    for c in range(len(polys)): nxt[start[c + 1] - 1] = start[c]
    Y1 = Y[nxt]; A = Y[:, :2]; D = Y1[:, :2] - A; cr = []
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
            if j <= i or nxt[i] == j or nxt[j] == i: continue
            zi = Y[i, 2] + tt[x, j] * (Y1[i, 2] - Y[i, 2]); zj = Y[j, 2] + uu[x, j] * (Y1[j, 2] - Y[j, 2])
            o, u = ((i, tt[x, j]), (j, uu[x, j])) if zi > zj else ((j, uu[x, j]), (i, tt[x, j]))
            cr.append((u[0] + u[1], o[0] + o[1], D[o[0]], D[u[0]], comp[u[0]], comp[o[0]]))
    nc = len(polys); lk = [[0] * nc for _ in range(nc)]
    for pu, po, do, du, cu, co in cr:
        if cu != co:
            s = 1 if do[0] * du[1] - do[1] * du[0] > 0 else -1
            lk[min(cu, co)][max(cu, co)] += s
    lks = tuple(lk[a][b] // 2 for a in range(nc) for b in range(a + 1, nc))
    assert all(lk[a][b] % 2 == 0 for a in range(nc) for b in range(nc))
    cr.sort(key=lambda c: c[0]); m = len(cr)
    und = [[c[0] for c in cr if c[4] == k] for k in range(nc)]          # under positions per component, sorted
    base = []; n_arcs = 0                                               # arc ids: per component max(1, #under)
    for k in range(nc): base.append(n_arcs); n_arcs += max(1, len(und[k]))
    def arc_of(k, pos):                                                 # arc of component k that contains position pos
        mk = len(und[k])
        if mk == 0: return base[k]
        return base[k] + sum(1 for x in und[k] if x < pos) % mk
    out = []
    for t in (-1, 2):
        Mx = [[0] * n_arcs for _ in range(n_arcs)]; seen = [0] * nc
        for row, (pu, po, do, du, cu, co) in enumerate(cr):
            mk = len(und[cu]); cin = base[cu] + seen[cu]; cout = base[cu] + (seen[cu] + 1) % mk; seen[cu] += 1
            ov = arc_of(co, po)
            left, right = (cout, cin) if do[0] * du[1] - do[1] * du[0] > 0 else (cin, cout)
            Mx[row][ov] += 1 - t; Mx[row][left] += t; Mx[row][right] += -1
        d = abs(bareiss([rw[:-1] for rw in Mx[:-1]])) if n_arcs > 1 else 1
        if t == 2:
            while d and d % 2 == 0: d //= 2
        out.append(d)
    return (lks, out[0], out[1])

M = int(sys.argv[1]); HS = [int(x) for x in sys.argv[2].split(',')]; TRIALS, seed = int(sys.argv[3]), int(sys.argv[4])
control = sys.argv[5] if len(sys.argv) > 5 else ''
rng = np.random.default_rng(seed); EPS = 0.02
STEP = ((1, 0), (-1, 0), (0, 1), (0, -1))

def random_walk(H):
    while True:
        c = (int(rng.integers(1, M - 1)), int(rng.integers(1, M - 1))); w = [c]
        for _ in range(H - 1):
            opts = [(c[0] + dx, c[1] + dy) for dx, dy in STEP if 1 <= c[0] + dx <= M - 2 and 1 <= c[1] + dy <= M - 2]
            c = opts[int(rng.integers(len(opts)))]; w.append(c)
        if abs(w[-1][0] - w[0][0]) + abs(w[-1][1] - w[0][1]) == 1: return w

def build():
    """cells[i] = cell of pass i; nx[i] = next pass on the same component; crossing i joins pass i and pass nx[i]."""
    cells = []; nx = []; comps = []
    for H in HS:
        w = random_walk(H); s = len(cells); cells += w; nx += [s + (i + 1) % H for i in range(H)]; comps.append(list(range(s, s + H)))
    h = len(cells); hts = rng.permutation(h) + rng.random(h) * 0.5; cross = []
    for i in range(h):
        a, b = cells[i], cells[nx[i]]; u = 0.1 + 0.8 * rng.random()
        if a[0] != b[0]: x = max(a[0], b[0]); pt = (x, a[1] + u); side = ('R' if b[0] > a[0] else 'L')
        else: y = max(a[1], b[1]); pt = (a[0] + u, y); side = ('T' if b[1] > a[1] else 'B')
        cross.append((pt, side, u))
    pv = [0] * h
    for i in range(h): pv[nx[i]] = i
    return cells, nx, pv, comps, hts, cross

def inner(pt, cell):
    x, y = pt
    if abs(x - round(x)) < 1e-12: return (x + EPS, y) if cell[0] >= round(x) else (x - EPS, y)
    return (x, y + EPS) if cell[1] >= round(y) else (x, y - EPS)

def polygons(cells, nx, pv, comps, hts, cross):
    out = []
    for cp in comps:
        P = []
        for i in cp:
            pin = inner(cross[pv[i]][0], cells[i]); pout = inner(cross[i][0], cells[i]); zc = 0.5 * (hts[i] + hts[nx[i]])
            P += [(pin[0], pin[1], hts[i]), (pout[0], pout[1], hts[i]), (cross[i][0][0], cross[i][0][1], zc)]
        out.append(np.array(P))
    return out

def around(cells, nx, cross, colour):
    S = {}
    for k, (pt, side, u) in enumerate(cross):
        a, b = cells[k], cells[nx[k]]; opp = {'R': 'L', 'L': 'R', 'T': 'B', 'B': 'T'}[side]
        S.setdefault((a, side), []).append((u, k)); S.setdefault((b, opp), []).append((u, k))
    out = []
    def side(cell, name, rev): return [k for u, k in sorted(S.get((cell, name), []), reverse=rev)]
    ds = [d for d in range(-(M - 1), M) if d % 2 == colour]
    if colour == 1: ds = ds[::-1]
    for d in ds:
        cl = [(i, i - d) for i in range(M) if 0 <= i - d < M]
        if colour == 0:
            for c in cl[::-1]: out += side(c, 'T', True) + side(c, 'L', True)
            for c in cl: out += side(c, 'B', False) + side(c, 'R', False)
        else:
            for c in cl: out += side(c, 'B', False) + side(c, 'R', False)
            for c in cl[::-1]: out += side(c, 'T', True) + side(c, 'L', True)
    return out

def book_polygons(cells, nx, pv, comps, hts, cross):
    h = len(cells); order = around(cells, nx, cross, 0); rev = around(cells, nx, cross, 1)
    assert sorted(order) == list(range(h)) and sorted(rev) == list(range(h))
    j = rev.index(order[0]); r2 = (rev[j:] + rev[:j]); r2 = [r2[0]] + r2[1:][::-1]
    selfcheck = (r2 == order)
    if control == 'row': order = sorted(range(h), key=lambda k: (cells[k][1], cells[k][0], cross[k][2]))
    page = {k: p for p, k in enumerate(order)}
    black = [i for i in range(h) if (cells[i][0] + cells[i][1]) % 2 == 0]; white = [i for i in range(h) if (cells[i][0] + cells[i][1]) % 2 == 1]
    black.sort(key=lambda i: hts[i]); white.sort(key=lambda i: hts[i], reverse=(control != 'up'))
    level = {i: b for b, i in enumerate(black + white)}
    out = []
    for cp in comps:
        P = []
        for i in cp:
            th = 2 * math.pi * page[i] / h; c, s = math.cos(th), math.sin(th); b0, b1 = level[i], level[nx[i]]
            P += [(0, 0, b0), (c, s, b0), (c, s, b1)]
        out.append(np.array(P, float))
    return out, selfcheck

res = {'same': 0, 'different': 0, 'selfcheck_bad': 0, 'linked': 0, 'nonzero_lk': 0}; kinds = {}
for trial in range(TRIALS):
    data = build()
    inv1 = invariant(polygons(*data), rng)
    Pb, ok = book_polygons(*data); inv2 = invariant(Pb, rng)
    res['same' if inv1 == inv2 else 'different'] += 1; res['selfcheck_bad'] += (not ok)
    res['linked'] += (inv1[1] != 0); res['nonzero_lk'] += any(inv1[0])
    kinds[inv1] = kinds.get(inv1, 0) + 1
print('grid %d x %d, passes per component %s, %d trials, seed %d, control %r' % (M, M, HS, TRIALS, seed, control))
print(res); print('distinct invariant values of the flat forms: %d; most common: %s' % (len(kinds), sorted(kinds.items(), key=lambda kv: -kv[1])[:5]))
