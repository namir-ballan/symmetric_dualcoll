#!/usr/bin/env python3
"""
Nameer's 'odometer' generator on tiered topologies (packet spraying).

h = one permutation of the ranks: move every rank to the next top-level unit; on wrap-around
apply the (recursively built) generator of the unit.  h is a single n-cycle, so its powers act
regularly on the ranks.

Checks (computational evidence only):
 1. h extends to an automorphism of the whole network (found by colour refinement with every
    rank image fixed; only switches are searched).
 2. Link classes, three ways:
    (a) union-find under that one extended generator,
    (b) under the extended generator plus symmetries that fix every rank,
    (c) 'load classes', defined from the ranks alone: links e,f are in one class iff they have
        the same capacity and the same vector L_e(d) = sum_u p_e(u, h^d u), d = 1..n-1.
 3. Reversal: p_{reverse(e)}(v,u) == p_e(u,v) for all flows and links.
"""
import sys, itertools, random
from collections import deque
from fractions import Fraction
from find_regular_group import *


def odometer_fattree(t, k):
    hh = k // 2
    lab = {l: i for i, l in enumerate(t.label)}
    h = {}
    for l, i in lab.items():
        if l[0] != "host":
            continue
        _, p, e, x = l
        if p < k - 1:
            img = (p + 1, e, x)
        elif e < hh - 1:
            img = (0, e + 1, x)
        else:
            img = (0, 0, (x + 1) % hh)
        h[i] = lab[("host",) + img]
    return h


def odometer_leafspine(t, L, hosts):
    lab = {l: i for i, l in enumerate(t.label)}
    h = {}
    for l, i in lab.items():
        if l[0] == "host":
            _, lf, x = l
            h[i] = lab[("host", lf + 1, x)] if lf < L - 1 else lab[("host", 0, (x + 1) % hosts)]
    return h


def extend_to_switches(t, fixed, rng=None, avoid_fixed=False):
    """Find an automorphism agreeing with `fixed` (a map on some nodes). Backtracking IR."""
    N = t.N
    base = refine(t.adj, [1 if t.rank[v] else 0 for v in range(N)])
    adj2 = [dict(a) for a in t.adj] + [{w + N: c for w, c in a.items()} for a in t.adj]

    def search(assign):
        col = [base[v] for v in range(N)] * 2
        for i, (x, y) in enumerate(assign.items()):
            col[x] = col[N + y] = 10 ** 6 + i
        col = refine(adj2, col)
        c1, c2 = {}, {}
        for v in range(N):
            c1.setdefault(col[v], []).append(v)
            c2.setdefault(col[N + v], []).append(v)
        if c1.keys() != c2.keys() or any(len(c1[k]) != len(c2[k]) for k in c1):
            return None
        open_ = [k for k in c1 if len(c1[k]) > 1]
        if not open_:
            s = [0] * N
            for k in c1:
                s[c1[k][0]] = c2[k][0]
            return s
        k = min(open_, key=lambda k: (len(c1[k]), c1[k][0]))
        w = c1[k][0]
        cands = list(c2[k])
        if rng:
            rng.shuffle(cands)
        if avoid_fixed:
            cands.sort(key=lambda y: y == w)
        for y in cands:
            a = dict(assign); a[w] = y
            r = search(a)
            if r is not None:
                return r
        return None
    s = search(dict(fixed))
    if s is None:
        return None
    for x in range(N):
        assert t.rank[x] == t.rank[s[x]]
        for w, cap in t.adj[x].items():
            assert t.adj[s[x]].get(s[w]) == cap
    return s


def classes_under(t, gens):
    parent = {}
    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (x, y) in t.arcs():
        for g in gens:
            ra, rb = find((x, y)), find((g[x], g[y]))
            if ra != rb:
                parent[ra] = rb
    return len({find(e) for e in t.arcs()})


def ps_loads(t):
    """p[(u,v)] = {arc: fraction} under equal next-hop spraying on hop-shortest DAGs."""
    N = t.N
    ranks = t.ranks()
    out = {}
    for v in ranks:
        d = [-1] * N
        d[v] = 0
        q = deque([v])
        while q:
            x = q.popleft()
            for y in t.adj[x]:
                if d[y] < 0:
                    d[y] = d[x] + 1
                    q.append(y)
        nxt = [[y for y in t.adj[x] if d[y] == d[x] - 1] for x in range(N)]
        for u in ranks:
            if u == v:
                continue
            load = {u: Fraction(1)}
            arcs = {}
            layer = [u]
            while layer:
                new = {}
                for x in layer:
                    if not nxt[x]:
                        continue
                    share = load[x] / len(nxt[x])
                    for y in nxt[x]:
                        arcs[(x, y)] = share
                        new[y] = new.get(y, 0) + share
                load.update(new)
                layer = list(new)
            out[(u, v)] = arcs
    return out


def analyse(t, h, label):
    ranks = t.ranks()
    n = len(ranks)
    # single n-cycle?
    x, L = ranks[0], 0
    while True:
        x = h[x]; L += 1
        if x == ranks[0]:
            break
    print(f"=== {label}: n={n}, N={t.N}; odometer is one cycle of length {L}")
    s = extend_to_switches(t, h, avoid_fixed=True)
    print(f"  extends to an automorphism of the whole network: {s is not None}")
    if s is None:
        return
    rng = random.Random(0)
    kernel = [extend_to_switches(t, {r: r for r in ranks}, rng=rng) for _ in range(8)]
    print(f"  (a) link classes under the one extended generator:            {classes_under(t, [s])}")
    print(f"  (b) ... plus symmetries that fix every rank:                   {classes_under(t, [s] + kernel)}")
    p = ps_loads(t)
    vec = {}
    for u in ranks:
        v = u
        for d in range(1, n):
            v = h[v]
            for e, f in p[(u, v)].items():
                vec.setdefault(e, {})
                vec[e][d] = vec[e].get(d, 0) + f
    sigs = {(t.adj[e[0]][e[1]], tuple(sorted(vv.items()))) for e, vv in vec.items()}
    unused = len(t.arcs()) - len(vec)
    print(f"  (c) load classes from the ranks alone (links carrying load):   {len(sigs)}   (links never used: {unused})")
    bad = sum(1 for (u, v), arcs in p.items() for (a, b), f in arcs.items() if p[(v, u)].get((b, a)) != f)
    print(f"  reversal p_rev(e)(v,u) = p_e(u,v) violated on {bad} (flow, link) incidences")


if __name__ == "__main__":
    for k in (4, 6):
        t = fattree(k)
        analyse(t, odometer_fattree(t, k), f"fat-tree k={k}")
        g = Grower(t); g.grow()
        print(f"  for comparison, the product group found by search: {g.link_classes()} link classes")
    t = leafspine(4, 2, 3)
    analyse(t, odometer_leafspine(t, 4, 3), "leaf-spine 4 leaves x 3 hosts")
    # contrast: reversal on a torus (not tiered), no odometer
    t = torus((5, 5))
    p = ps_loads(t)
    bad = sum(1 for (u, v), arcs in p.items() for (a, b), f in arcs.items() if p[(v, u)].get((b, a)) != f)
    tot = sum(len(a) for a in p.values())
    print(f"=== torus 5x5 (not tiered): reversal violated on {bad} of {tot} (flow, link) incidences")
