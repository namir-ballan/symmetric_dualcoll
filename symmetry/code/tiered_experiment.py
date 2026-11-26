#!/usr/bin/env python3
"""
Tiered topologies under packet spraying: checks for the section
"Tiered topologies: an explicit regular group" (computational evidence only).

 1. Level lemma: the level of the pair (u, h^d u) depends only on d.
 2. L_e(d) = sum_u p_e(u, h^d u) depends on d only through its level, and is nondecreasing in it.
 3. Closed form: expanding the hierarchical tree T* over the n powers of the odometer h, pairs
    (T*,T*), equal rates, delivers  min_e n C_e / (2 sum_l nu*_l L_e(l)),  compared with T17.
 4. Kruskal by gcd on Z_n agrees with ordinary Kruskal for random even weights.
"""
import random
from fractions import Fraction
from math import gcd
from find_regular_group import *
from odometer_experiment import odometer_fattree, odometer_leafspine, ps_loads


def unit_level(t, u, v):
    a, b = t.label[u], t.label[v]
    for lev, upto in enumerate(range(len(a) - 1, 0, -1), start=1):
        if a[1:upto] == b[1:upto]:
            return lev
    raise ValueError


def study(t, h, name, closed=None):
    ranks = t.ranks()
    n = len(ranks)
    p = ps_loads(t)
    power = {r: r for r in ranks}
    lvl, L = {}, {}
    ok_level = True
    for d in range(1, n):
        power = {r: h[power[r]] for r in ranks}
        ls = {unit_level(t, u, power[u]) for u in ranks}
        ok_level &= len(ls) == 1
        lvl[d] = ls.pop()
        for u in ranks:
            for e, f in p[(u, power[u])].items():
                L.setdefault(e, {})
                L[e][d] = L[e].get(d, 0) + f
    levels = sorted(set(lvl.values()))
    level_only = mono = True
    Lbar = {}
    for e, vec in L.items():
        byl = {}
        for d in range(1, n):
            byl.setdefault(lvl[d], set()).add(vec.get(d, 0))
        level_only &= all(len(s) == 1 for s in byl.values())
        vals = [max(byl[l]) for l in levels]
        mono &= all(vals[i] <= vals[i + 1] for i in range(len(vals) - 1))
        Lbar[e] = dict(zip(levels, vals))
    # hierarchical tree: Kruskal with weight = level
    pairs = sorted(((unit_level(t, u, v), u, v) for i, u in enumerate(ranks) for v in ranks[i + 1:]))
    par = {r: r for r in ranks}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    T, nu = [], {}
    for l, u, v in pairs:
        if find(u) != find(v):
            par[find(u)] = find(v); T.append((u, v)); nu[l] = nu.get(l, 0) + 1
    # expand over the n powers, pairs (T,T), unit rate each
    load = {}
    s = {r: r for r in ranks}
    images = set()
    for j in range(n):
        images.add(frozenset(frozenset((s[u], s[v])) for u, v in T))
        for u, v in T:
            for a, b in ((s[u], s[v]), (s[v], s[u])):
                for e, f in p[(a, b)].items():
                    load[e] = load.get(e, 0) + f
        s = {r: h[s[r]] for r in ranks}
    total = n * min(Fraction(t.adj[e[0]][e[1]]) / load[e] for e in load)
    formula = min(n * Fraction(t.adj[e[0]][e[1]]) / (2 * sum(nu[l] * Lbar[e][l] for l in levels)) for e in Lbar)
    print(f"=== {name}: n={n}")
    print(f"  level of (u, h^d u) depends only on d: {ok_level};  L_e(d) depends only on the level: {level_only};  nondecreasing: {mono}")
    print(f"  hierarchical tree edge counts by level: {nu};  distinct images under the n powers: {len(images)}")
    print(f"  delivered by the n pairs with equal rates: {total} = {float(total):.5f};  row formula: {formula}"
          + (f";  T17 closed form: {closed} = {float(closed):.5f}" if closed is not None else ""))


def gcd_kruskal(n, W):
    """W[d] for d=1..n-1 with W[d]=W[n-d]. Returns MST cost on Z_n with weight W[(v-u) mod n]."""
    g, cost = n, 0
    for d in sorted(range(1, n // 2 + 1), key=lambda d: W[d]):
        g2 = gcd(g, d)
        cost += (g - g2) * W[d]
        g = g2
        if g == 1:
            break
    return cost


def brute_kruskal(n, W):
    edges = sorted((W[(v - u) % n], u, v) for u in range(n) for v in range(u + 1, n))
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    c = 0
    for w, u, v in edges:
        if find(u) != find(v):
            par[find(u)] = find(v); c += w
    return c


if __name__ == "__main__":
    for k, caps in ((4, (1, 1, 1)), (4, (1, Fraction(1, 4), Fraction(1, 10))), (6, (1, 1, 1)), (6, (2, 1, Fraction(1, 2)))):
        t = fattree(k, caps)
        n = k ** 3 // 4
        closed = Fraction(n, 2) * min(Fraction(caps[0]) / (n - 1), Fraction(caps[1]) / (k * k // 2 - 1), Fraction(caps[2]) / (k - 1))
        study(t, odometer_fattree(t, k), f"fat-tree k={k} caps={tuple(map(str, caps))}", closed)
    t = leafspine(4, 2, 3); study(t, odometer_leafspine(t, 4, 3), "leaf-spine 4x3 (2 spines)")
    t = leafspine(6, 3, 8); study(t, odometer_leafspine(t, 6, 8), "leaf-spine 6x8 (3 spines)")
    rng = random.Random(3)
    bad = trials = 0
    for n in (6, 8, 12, 15, 16, 30, 36, 64):
        for _ in range(40):
            W = [0] * n
            for d in range(1, n // 2 + 1):
                W[d] = W[n - d] = rng.randint(1, 9)
            trials += 1
            bad += gcd_kruskal(n, W) != brute_kruskal(n, W)
    print(f"=== Kruskal by gcd vs ordinary Kruskal on Z_n: {bad} mismatches in {trials} random trials")
