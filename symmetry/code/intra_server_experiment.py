#!/usr/bin/env python3
"""
Does T48's monotonicity hypothesis survive servers with fast internal links?
Two-level networks: S servers of g GPUs, every GPU also linked to one shared outside switch
(capacity C_net).  Inside a server: (a) a clique of links of capacity C_nv, or (b) an NVLink
switch with GPU-switch links of capacity C_nv.  PS model, hop-count spraying.
Odometer digits: x_1 = GPU index (k_1 = g), x_2 = server (k_2 = S).
Computational evidence only.
"""
from fractions import Fraction as F
from find_regular_group import Topo
from odometer_experiment import ps_loads, extend_to_switches


def build(S, g, inside, C_nv, C_net):
    t = Topo(f"{S} servers x {g} GPUs, {inside}, C_nv={C_nv}, C_net={C_net}")
    top = t.node("top", False)
    gpu = {(i, s): t.node(("gpu", i, s)) for s in range(S) for i in range(g)}
    for s in range(S):
        if inside == "clique":
            for i in range(g):
                for j in range(i + 1, g):
                    t.link(gpu[(i, s)], gpu[(j, s)], C_nv)
        else:
            nv = t.node(("nvswitch", s), False)
            for i in range(g):
                t.link(gpu[(i, s)], nv, C_nv)
        for i in range(g):
            t.link(gpu[(i, s)], top, C_net)
    h = {}
    for (i, s), v in gpu.items():
        h[v] = gpu[(i, s + 1)] if s < S - 1 else gpu[((i + 1) % g, 0)]
    return t, gpu, h


def expanded_load(t, h, p, tree):
    """Load per link of the n pairs h^j(T,T), each at rate 1/n (total rate 1)."""
    ranks = t.ranks(); n = len(ranks)
    load = {}
    s = {r: r for r in ranks}
    for _ in range(n):
        for u, v in tree:
            for a, b in ((s[u], s[v]), (s[v], s[u])):
                for e, f in p[(a, b)].items():
                    load[e] = load.get(e, 0) + f / n
        s = {r: h[s[r]] for r in ranks}
    return load


def best_mix(t, loads):
    """max total rate over mixes r*A + (1-r)*B, r on a grid of 2000 steps."""
    A, B = loads
    best = (0, None)
    for k in range(2001):
        r = F(k, 2000)
        ratio = max((r * A.get(e, 0) + (1 - r) * B.get(e, 0)) / t.adj[e[0]][e[1]]
                    for e in set(A) | set(B))
        if 1 / ratio > best[0]:
            best = (1 / ratio, r)
    return best


def study(S, g, inside, C_nv, C_net):
    t, gpu, h = build(S, g, inside, C_nv, C_net)
    n = S * g
    assert extend_to_switches(t, h) is not None, "odometer is not a symmetry"
    p = ps_loads(t)
    ranks = t.ranks()
    lvl = {}
    power = {r: r for r in ranks}
    L = {}
    for d in range(1, n):
        power = {r: h[power[r]] for r in ranks}
        lvl[d] = 1 if d % S == 0 else 2
        for u in ranks:
            for e, f in p[(u, power[u])].items():
                L.setdefault(e, {}); L[e][d] = L[e].get(d, 0) + f
    def kind(e):
        a, b = t.label[e[0]], t.label[e[1]]
        if "top" in (a, b):
            return "GPU-outside"
        return "inside server"
    report = {}
    for e, vec in L.items():
        byl = {1: set(), 2: set()}
        for d in range(1, n):
            byl[lvl[d]].add(vec.get(d, 0))
        report.setdefault(kind(e), set()).add((tuple(sorted(byl[1])), tuple(sorted(byl[2]))))
    print(f"=== {t.name}  (n={n})")
    for k, v in sorted(report.items()):
        print(f"  {k:14s} links: (loads at level-1 offsets, loads at level-2 offsets) = {sorted(v)[:3]}")
    # trees
    star_in = [(gpu[(0, s)], gpu[(i, s)]) for s in range(S) for i in range(1, g)] + \
              [(gpu[(0, 0)], gpu[(0, s)]) for s in range(1, S)]
    path_in = [(gpu[(i, s)], gpu[(i + 1, s)]) for s in range(S) for i in range(g - 1)] + \
              [(gpu[(0, 0)], gpu[(0, s)]) for s in range(1, S)]
    no_in = [(gpu[(0, 0)], gpu[(i, s)]) for s in range(1, S) for i in range(g)] + \
            [(gpu[(0, 1)], gpu[(i, 0)]) for i in range(1, g)]
    for T in (star_in, path_in, no_in):
        assert len(T) == n - 1
    ld = {name: expanded_load(t, h, p, T) for name, T in
          (("star", star_in), ("path", path_in), ("none", no_in))}
    val = lambda A: 1 / max(A[e] / t.adj[e[0]][e[1]] for e in A)
    v_mix, r = best_mix(t, (ld["star"], ld["none"]))
    print(f"  hierarchical tree, star inside servers: {float(val(ld['star'])):.4f}"
          f"   path inside servers: {float(val(ld['path'])):.4f}"
          f"   no links inside servers: {float(val(ld['none'])):.4f}")
    print(f"  best mix of (star-hierarchical, none-inside): {float(v_mix):.4f} at weight {float(r):.3f} on the hierarchical tree")
    if inside == "clique":
        f1 = F(n) * C_net / (2 * (S - 1))
        f2 = F(n) * (C_net + (g - 1) * C_nv) / (2 * (n - 1))
        print(f"  upper bounds: n C_net/(2(S-1)) = {float(f1):.4f},  n(C_net+(g-1)C_nv)/(2(n-1)) = {float(f2):.4f};"
              f"  hierarchical optimal iff C_nv >= S C_net/(S-1) = {float(F(S) * C_net / (S - 1)):.3f}")


if __name__ == "__main__":
    for C_nv in (F(4), F(1, 2), F(1, 4)):
        study(4, 4, "clique", C_nv, F(1))
    for C_nv in (F(18), F(1, 2)):
        study(4, 4, "nvswitch", C_nv, F(1))
