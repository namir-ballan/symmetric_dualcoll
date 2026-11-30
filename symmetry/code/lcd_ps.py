"""PS pairs: class loads of a pair under a rank group, and an exact test of whether an integer
arc load z splits into l pairs (in-arborescence + out-arborescence with a common root).

Test (exact, by Edmonds' branching theorem with prescribed root multiset, used twice): z is a sum
of l pairs iff there is an integer split z = x + (z - x) with
  rho_v = l - x(out(v)) >= 0 = l - (z-x)(in(v))       (same root multiset for both halves)
  sum_v rho_v = l
  x(out(X))     >= rho(V\\X)   for every nonempty X   (in-arborescences with roots rho)
  (z-x)(in(X))  >= rho(V\\X)   for every nonempty X   (out-arborescences with roots rho)
The same system with real x is exactly membership of z/l in the pair polytope (see the note), so
LP-feasible & MILP-infeasible = failure of the integer decomposition property."""
import itertools, math, random
from fractions import Fraction as F
from collections import defaultdict
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

def random_arborescence(n, r, rng):
    """random spanning in-arborescence (parent map) rooted at r via random attachment order"""
    order = [v for v in range(n) if v != r]; rng.shuffle(order)
    placed = [r]; par = {}
    for v in order:
        par[v] = rng.choice(placed); placed.append(v)
    return par

def pair_arcs(par_in, par_out):
    """arc multiset of the pair: child->parent of the in-tree, parent->child of the out-tree"""
    z = defaultdict(int)
    for v, p in par_in.items(): z[(v, p)] += 1
    for v, p in par_out.items(): z[(p, v)] += 1
    return z

def split_system(n, z, l, integer):
    arcs = sorted(a for a, c in z.items() if c > 0)
    ai = {a: i for i, a in enumerate(arcs)}; m = len(arcs)
    rows = []; lo = []; hi = []
    def row(coef, a, b):
        r = np.zeros(m)
        for k, v in coef.items(): r[k] += v
        rows.append(r); lo.append(a); hi.append(b)
    for v in range(n):   # coupling: x(out v) + x(in v) = z(in v);  x(out v) <= l
        c = defaultdict(float)
        for a in arcs:
            if a[0] == v: c[ai[a]] += 1
            if a[1] == v: c[ai[a]] += 1
        zin = sum(z[a] for a in arcs if a[1] == v)
        row(c, zin, zin)
        c2 = {ai[a]: 1.0 for a in arcs if a[0] == v}
        row(c2, -np.inf, l)
    row({i: 1.0 for i in range(m)}, l * (n - 1), l * (n - 1))
    for k in range(1, n):
        for X in itertools.combinations(range(n), k):
            Xs = set(X); rest = n - k
            # x(out X) + sum_{v not in X} x(out v) >= l*rest
            c = defaultdict(float)
            for a in arcs:
                if a[0] in Xs and a[1] not in Xs: c[ai[a]] += 1
                if a[0] not in Xs: c[ai[a]] += 1
            row(c, l * rest, np.inf)
            # z(in X) - x(in X) + sum_{v not in X} x(out v) >= l*rest
            c = defaultdict(float); const = 0
            for a in arcs:
                if a[1] in Xs and a[0] not in Xs: c[ai[a]] -= 1; const += z[a]
                if a[0] not in Xs: c[ai[a]] += 1
            row(c, l * rest - const, np.inf)
    A = np.array(rows)
    ub = np.array([z[a] for a in arcs], dtype=float)
    res = milp(np.zeros(m), constraints=LinearConstraint(A, np.array(lo), np.array(hi)),
               integrality=np.ones(m) if integer else np.zeros(m), bounds=Bounds(np.zeros(m), ub),
               options={'time_limit': 60})
    return res.status == 0

def decomposable(n, z, l):  return split_system(n, z, l, True)
def in_pair_polytope(n, z, l): return split_system(n, z, l, False)

def class_load_pair(par_in, par_out, cid, sizes):
    """y (combined), y_in, y_out on arcs for one unit of rate spread over the pair's class"""
    nu_in = defaultdict(int); nu_out = defaultdict(int)
    for v, p in par_in.items(): nu_in[cid[(v, p)]] += 1
    for v, p in par_out.items(): nu_out[cid[(p, v)]] += 1
    y = {}; yi = {}; yo = {}
    for a, c in cid.items():
        if nu_in.get(c, 0): yi[a] = F(nu_in[c], sizes[c])
        if nu_out.get(c, 0): yo[a] = F(nu_out[c], sizes[c])
        if nu_in.get(c, 0) + nu_out.get(c, 0): y[a] = F(nu_in.get(c, 0) + nu_out.get(c, 0), sizes[c])
    return y, yi, yo
