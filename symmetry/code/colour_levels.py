#!/usr/bin/env python3
"""
Assigning levels to pair colours (computational evidence only).

Goal: f: colours -> levels such that lambda(u,v) = f(c(u,v)) is an ultrametric on the ranks
(every triangle has its two largest levels equal), i.e. 'within level <= j' is an equivalence for
every j; with as many levels as possible.

 (1) Nameer's DAG: an edge c2 -> c1 (f(c2) <= f(c1)) whenever c(u,v1) = c(u,v2) = c1 and
     c(v1,v2) = c2; levels = longest-path depth in the condensation.  Checked for the ultrametric.
 (2) Closure: a colour set C is closed if {(u,v): c(u,v) in C} plus the diagonal is an
     equivalence; closure(C) = all colours inside the components of C's relation.  Levels are a
     chain of closed sets; greedy takes the smallest cover each time; exhaustive search finds the
     longest chain when the closed sets are few.
"""
import sys, itertools
from find_regular_group import *
from find_regular_group import Grower


def analyse(t):
    g = Grower(t)
    R = g.ranks
    n = len(R)
    c = g.cls
    cols = sorted({c[x][y] for x in R for y in R if x != y})
    ci = {k: i for i, k in enumerate(cols)}
    # (1) DAG
    edges = set()
    for u in R:
        by = {}
        for v in R:
            if v != u:
                by.setdefault(c[u][v], []).append(v)
        for c1, vs in by.items():
            for v1 in vs:
                for v2 in vs:
                    if v1 != v2:
                        edges.add((c[v1][v2], c1))
    # also: f(c(u,v)) = f(c(v,u)) (levels are symmetric)
    for x in R:
        for y in R:
            if x != y:
                edges.add((c[x][y], c[y][x])); edges.add((c[y][x], c[x][y]))
    # SCC via reachability (few colours)
    reach = {a: {a} for a in cols}
    changed = True
    adj = {a: set() for a in cols}
    for a, b in edges:
        adj[a].add(b)
    for a in cols:
        stack = [a]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in reach[a]:
                    reach[a].add(y); stack.append(y)
    comp = {a: frozenset(b for b in cols if b in reach[a] and a in reach[b]) for a in cols}
    depth = {}
    def d(a):
        if comp[a] in depth:
            return depth[comp[a]]
        preds = {b for b in cols if a in reach[b] and comp[b] != comp[a]}
        depth[comp[a]] = 1 + max((d(b) for b in preds), default=0)
        return depth[comp[a]]
    fdag = {a: d(a) for a in cols}

    def ultrametric(f):
        bad = 0
        for u in R:
            for v in R:
                if v == u:
                    continue
                for w in R:
                    if w == u or w == v:
                        continue
                    if f[c[v][w]] > max(f[c[u][v]], f[c[u][w]]):
                        bad += 1
        return bad

    bad_dag = ultrametric(fdag)
    # (2) closure lattice
    idx = {r: i for i, r in enumerate(R)}

    def closure(C):
        par = list(range(n))
        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]; a = par[a]
            return a
        for x in R:
            for y in R:
                if x != y and c[x][y] in C:
                    a, b = find(idx[x]), find(idx[y])
                    if a != b:
                        par[a] = b
        comps = {}
        for r in R:
            comps.setdefault(find(idx[r]), []).append(r)
        D = frozenset(c[x][y] for blk in comps.values() for x in blk for y in blk if x != y)
        return D, max(len(b) for b in comps.values())

    full = frozenset(cols)
    chain, C = [], frozenset()
    while C != full:
        best = min((closure(C | {a}) for a in cols if a not in C), key=lambda z: (z[1], len(z[0])))
        C = best[0]
        chain.append(best[1])
    # longest chain by exhaustive search over covers (memoized), capped
    memo, count = {}, [0]
    def longest(C):
        if C == full:
            return 0
        if C in memo:
            return memo[C]
        count[0] += 1
        if count[0] > 4000:
            raise RuntimeError
        ups = {closure(C | {a})[0] for a in cols if a not in C}
        mins = [D for D in ups if not any(E < D for E in ups)]
        memo[C] = 1 + max(longest(D) for D in mins)
        return memo[C]
    try:
        lmax = longest(frozenset())
    except RuntimeError:
        lmax = None
    nl_dag = len(set(fdag.values()))
    print(f"{t.name[:44]:44s} n={n:3d} colours={len(cols):3d} | DAG: {nl_dag} levels, ultrametric "
          f"{'YES' if bad_dag == 0 else 'NO (' + str(bad_dag) + ' bad triangles)'} | closure greedy: unit sizes {chain} "
          f"({len(chain)} levels), longest chain {lmax}", flush=True)


if __name__ == "__main__":
    from intra_server_experiment2 import rail
    from tiered_definition_check import superpod
    for mk in [lambda: star(6), lambda: leafspine(4, 2, 3), lambda: fattree(4), lambda: fattree(6),
               lambda: rail(4, 4)[0], lambda: rail(3, 5)[0], lambda: superpod(2, 3, 4)[0],
               lambda: hyperx(3, 4, 2), lambda: torus((4, 4)), lambda: torus((3, 5)), lambda: torus((6, 6)),
               lambda: hypercube(4), lambda: ring(12), lambda: dragonfly(2, 1, 1), lambda: ccc(3)]:
        analyse(mk())
