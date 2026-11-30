"""Tree count of logical loads on tiered topologies (note tree_count_levels_note.md).
Exact MILP (scipy/HiGHS) for the minimum number of symmetric pairs P(T) = (T,T) covering a
direction-symmetric load x exactly, over all spanning trees of K_n (Pruefer), small n.
Restricting to symmetric pairs gives an upper bound on the true minimum; where it meets the
lower bound W/beta it is the true minimum. Evidence only, not proof."""
import itertools, sys, time, math
from fractions import Fraction as F
from math import prod
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

def prufer_trees(n):
    for seq in itertools.product(range(n), repeat=n-2):
        deg = [1]*n
        for s in seq: deg[s] += 1
        edges = []
        seq = list(seq)
        import heapq
        leaves = [i for i in range(n) if deg[i] == 1]
        heapq.heapify(leaves)
        for s in seq:
            leaf = heapq.heappop(leaves)
            edges.append((min(leaf, s), max(leaf, s)))
            deg[s] -= 1
            if deg[s] == 1: heapq.heappush(leaves, s)
        u = heapq.heappop(leaves); v = heapq.heappop(leaves)
        edges.append((min(u, v), max(u, v)))
        yield tuple(sorted(edges))

class Tiered:
    def __init__(self, ks):
        self.ks = tuple(ks); self.L = len(ks); self.n = prod(ks)
        self.digits = list(itertools.product(*[range(k) for k in reversed(ks)]))
        self.digits = [tuple(reversed(d)) for d in self.digits]  # d[0] = level-1 digit
        self.idx = {d: i for i, d in enumerate(self.digits)}
        self.edges = [(u, v) for u in range(self.n) for v in range(u+1, self.n)]
        self.eidx = {e: i for i, e in enumerate(self.edges)}
    def level(self, u, v):
        du, dv = self.digits[u], self.digits[v]
        return max(l+1 for l in range(self.L) if du[l] != dv[l])
    def off(self, u, v):
        return tuple((b-a) % k for a, b, k in zip(self.digits[u], self.digits[v], self.ks))

def solve_tau(n, edges, x, trees=None, time_limit=600, verbose=False, lb=None):
    """x: dict edge->Fraction (zero edges excluded from support). Return (tau, solution)."""
    eidx = {e: i for i, e in enumerate(edges)}
    supp = {e for e in edges if x.get(e, 0) > 0}
    if trees is None: trees = prufer_trees(n)
    cols = []; ubs = []
    for T in trees:
        if all(e in supp for e in T):
            cols.append(T); ubs.append(min(x[e] for e in T))
    m = len(cols); E = len(edges)
    if verbose: print('  trees in support:', m, flush=True)
    # variables: w (m), z (m)
    scale = 1
    rows, cs, vals = [], [], []
    for j, T in enumerate(cols):
        for e in T:
            rows.append(eidx[e]); cs.append(j); vals.append(1.0)
    # coupling rows: w_j - U_j z_j <= 0
    for j in range(m):
        rows.append(E + j); cs.append(j); vals.append(1.0)
        rows.append(E + j); cs.append(m + j); vals.append(-float(ubs[j]))
    A = csc_matrix((vals, (rows, cs)), shape=(E + m, 2*m))
    xv = np.array([float(x.get(e, 0)) for e in edges])
    lo = np.concatenate([xv, -np.inf*np.ones(m)]); hi = np.concatenate([xv, np.zeros(m)])
    cons = [LinearConstraint(A, lo, hi)]
    if lb is not None:
        row = np.concatenate([np.zeros(m), np.ones(m)])
        cons.append(LinearConstraint(row.reshape(1, -1), lb, np.inf))
    c = np.concatenate([np.zeros(m), np.ones(m)])
    integrality = np.concatenate([np.zeros(m), np.ones(m)])
    bounds = Bounds(np.zeros(2*m), np.concatenate([np.array([float(u) for u in ubs]), np.ones(m)]))
    t0 = time.time()
    res = milp(c, constraints=cons, integrality=integrality, bounds=bounds,
               options={'time_limit': time_limit, 'disp': verbose, 'mip_rel_gap': 0})
    sol = None
    if res.x is not None:
        w = res.x[:m]; z = res.x[m:]
        sol = [(cols[j], w[j]) for j in range(m) if z[j] > 0.5 and w[j] > 1e-12]
    return res, sol, time.time() - t0

def level_counts(t):
    E = [0]*(t.L+1)
    for (u, v) in t.edges: E[t.level(u, v)] += 1
    return E

def in_Q(t, y):
    n = t.n; ns = [prod(t.ks[:j]) for j in range(t.L+1)]
    if any(v < 0 for v in y[1:]): return False
    if sum(y[1:]) != n-1: return False
    Y = 0
    for j in range(1, t.L):
        Y += y[j]
        if Y > n - F(n, ns[j]): return False
    return True


def face_trees(t, y):
    """all spanning trees of K_n that respect the tight levels of profile y and use only loaded levels"""
    n = t.n; ns = [prod(t.ks[:j]) for j in range(t.L+1)]
    tight = []; Y = 0
    for j in range(1, t.L):
        Y += y[j]
        if Y == n - F(n, ns[j]): tight.append(j)
    loaded = {j for j in range(1, t.L+1) if y[j] > 0}
    out = []
    for T in prufer_trees(n):
        cnt = [0]*(t.L+1)
        ok = True
        for (u, v) in T:
            l = t.level(u, v)
            if l not in loaded: ok = False; break
            cnt[l] += 1
        if not ok: continue
        Yc = 0; good = True
        for j in range(1, t.L):
            Yc += cnt[j]
            if j in tight and Yc != n - n//ns[j]: good = False; break
        if good: out.append(T)
    return out, tight

def check(ks, y, tl=600):
    t = Tiered(ks); E = level_counts(t)
    y = [F(0)] + [F(v) for v in y]
    assert in_Q(t, y)
    c = [None] + [y[j]/E[j] for j in range(1, t.L+1)]
    x = {e: c[t.level(*e)] for e in t.edges}
    LB = E[t.L]/y[t.L]
    lattice = all((c[j]/c[t.L]).denominator == 1 for j in range(1, t.L+1)) and LB.denominator == 1
    trees, tight = face_trees(t, y)
    res, sol, dt = solve_tau(t.n, t.edges, x, trees=trees, time_limit=tl, lb=math.ceil(LB))
    tau = len(sol) if sol else None
    # verify exactly-ish
    if sol:
        load = {e: 0.0 for e in t.edges}
        for T, w in sol:
            for e in T: load[e] += w
        err = max(abs(load[e] - float(x[e])) for e in t.edges)
    else: err = None
    print(f"ks={ks} y={[str(v) for v in y[1:]]} tight={tight} c/c_L={[str(c[j]/c[t.L]) for j in range(1,t.L+1)]} W/c_L={LB} lattice={lattice} face_trees={len(trees)} tau={tau} status={res.status} err={err} t={dt:.1f}s", flush=True)

def run_full(ks, y, tl=300):
    """non-whole-multiple level-uniform loads: all trees, MILP with time limit"""
    t = Tiered(ks); E = level_counts(t)
    y = [F(0)] + [F(v) for v in y]
    assert in_Q(t, y)
    c = [None] + [y[j]/E[j] for j in range(1, t.L+1)]
    x = {e: c[t.level(*e)] for e in t.edges if c[t.level(*e)] > 0}
    LB = E[t.L]/y[t.L]
    res, sol, dt = solve_tau(t.n, t.edges, x, time_limit=tl, lb=math.ceil(LB))
    tau = len(sol) if sol else None
    bound = getattr(res, 'mip_dual_bound', None)
    print(f"ks={ks} y={[str(v) for v in y[1:]]} W/c_L={float(LB):.3f} symmetric-pair tau={tau} status={res.status} (0=optimal,1=time limit) dual_bound={bound} t={dt:.1f}s", flush=True)

def shift_expansion_23():
    from collections import Counter
    t = Tiered((2, 3)); n = t.n; I = t.idx
    T = [((0,0),(1,0)), ((0,1),(1,1)), ((0,2),(1,2)), ((0,0),(0,1)), ((0,1),(1,2))]
    nu = Counter()
    for a, b in T:
        u, v = I[a], I[b]; nu[t.off(u, v)] += 1; nu[t.off(v, u)] += 1
    x = {(u, v): F(nu[t.off(u, v)], n) for (u, v) in t.edges if nu[t.off(u, v)]}
    res, sol, dt = solve_tau(n, t.edges, x)
    print(f"shift expansion of a hierarchical tree on (2,3), top offsets (0,1),(1,1): tau={len(sol)} lower bound n={n}", flush=True)

if __name__ == '__main__':
    print("== whole-multiple level-uniform loads (minimal-face trees only) ==")
    check((2,3), (3,2)); check((3,2), (4,1)); check((3,2), (2,3)); check((2,3), (1,4))
    check((2,2,2), (4,2,1)); check((2,4), (4,3)); check((4,2), (6,1))
    print("== other loads ==")
    shift_expansion_23()
    n = 5; edges = [(u, v) for u in range(n) for v in range(u+1, n)]
    res, sol, dt = solve_tau(n, edges, {e: F(1) for e in edges})
    print(f"single switch n=5, uniform load: symmetric-pair tau={len(sol)}, W/c=5/2", flush=True)
    for y in [(2,1), (1,2), (0,3), (F(3,2),F(3,2)), (F(1,2),F(5,2))]:
        run_full((2,2), y)
    run_full((2,3), (F(5,2),F(5,2)), tl=300)
