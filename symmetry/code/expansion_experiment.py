#!/usr/bin/env python3
"""
What does the expansion need from the n permutations?  k x k torus, unit capacities,
scheduler-routed, every tree edge is a physical link (so a tree loads both arcs of each
of its n-1 links once).  OPT = |E| C / (2(n-1)) (T16).

We spread rate evenly over the images of one or two representative trees under a set
Sigma of automorphisms and report  (total rate achievable with equal rates) / OPT,
which equals (average link load) / (maximum link load).
Computational evidence only.
"""
import random, sys
from find_regular_group import *

def tree_edges_comb(k, idx):
    """all rows, plus column 0"""
    E = []
    for y in range(k):
        for x in range(k - 1):
            E.append((idx[(x, y)], idx[(x + 1, y)]))
    for y in range(k - 1):
        E.append((idx[(0, y)], idx[(0, y + 1)]))
    return E

def ratio(t, trees, sigmas):
    load = {}
    for T in trees:
        for s in sigmas:
            for (a, b) in T:
                e = frozenset((s[a], s[b]))
                load[e] = load.get(e, 0) + 1
    nlinks = len(t.arcs()) // 2
    return (sum(load.values()) / nlinks) / max(load.values())

def random_automorphism(g, rng, u=None):
    """Individualization-refinement with random choices (no coherence rules)."""
    N, t = g.N, g.t
    assign = {}
    if u is not None:
        assign[g.v0] = u
    while True:
        col = [g.base[v] for v in range(N)] * 2
        for i, (x, y) in enumerate(assign.items()):
            col[x] = col[N + y] = 10 ** 6 + i
        col = refine(g.adj2, col)
        c1, c2 = {}, {}
        for v in range(N):
            c1.setdefault(col[v], []).append(v)
            c2.setdefault(col[N + v], []).append(v)
        assert all(len(c1[k]) == len(c2[k]) for k in c1)
        open_ = [k for k in c1 if len(c1[k]) > 1]
        if not open_:
            s = [0] * N
            for k in c1:
                s[c1[k][0]] = c2[k][0]
            for x in range(N):
                for w, cap in t.adj[x].items():
                    assert t.adj[s[x]].get(s[w]) == cap
            return s
        k = min(open_, key=lambda k: (len(c1[k]), c1[k][0]))
        assign[c1[k][0]] = rng.choice(c2[k])

if __name__ == "__main__":
    rng = random.Random(1)
    for k in (5, 6, 8):
        t = torus((k, k))
        idx = {lab: i for i, lab in enumerate(t.label)}
        g = Grower(t); g.grow()
        assert g.verify() and len(g.elems) == k * k
        A = list(g.elems.values())
        T = tree_edges_comb(k, idx)
        rot = [idx[(lab[1], lab[0])] for lab in t.label]         # swap the two axes
        Tt = [(rot[a], rot[b]) for a, b in T]
        n = k * k
        print(f"--- torus {k}x{k}, n={n}, representative = comb tree (all rows + one column)")
        print(f"  regular group A found by the algorithm, comb only ({n} trees):        {ratio(t,[T],A):.3f}"
              f"   [predicted (k+1)/(2k) = {(k+1)/(2*k):.3f}]")
        print(f"  regular group A, comb and its transpose ({2*n} trees):                 {ratio(t,[T,Tt],A):.3f}")
        trans = [random_automorphism(g, rng, u) for u in g.ranks]
        print(f"  one arbitrary symmetry v0->u per u, comb and transpose ({2*n} trees):  {ratio(t,[T,Tt],trans):.3f}")
        for m in (1, 4, 16):
            vals = []
            for _ in range(5):
                S = [random_automorphism(g, rng) for _ in range(m * n)]
                vals.append(ratio(t, [T], S))
            print(f"  {m*n:5d} uniformly random symmetries, comb only:                       {sum(vals)/len(vals):.3f}")
    # ring: the incoherent choice 'identity plus reflections'
    for n in (8, 16):
        t = ring(n)
        path = [(i, i + 1) for i in range(n - 1)]
        refl = [list(range(n))] + [[(u - x) % n for x in range(n)] for u in range(1, n)]
        rots = [[(u + x) % n for x in range(n)] for u in range(n)]
        print(f"--- ring n={n}, representative = Hamiltonian path: rotations {ratio(t,[path],rots):.3f}, "
              f"identity+reflections {ratio(t,[path],refl):.3f}  [predicted (n-1)/n = {(n-1)/n:.3f}]")
