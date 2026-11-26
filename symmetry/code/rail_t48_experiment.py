#!/usr/bin/env python3
"""
Fixed T48 (single-row certificate) on rail-optimized networks, with the product group
A = Z_g (GPU index, rails rotate) x Z_S (server index).  Computational evidence only.

For a tree T: expand over the n elements of A at equal rates; mu*(T) = n / max_e load_e/C_e.
Certificate: on the binding row e0 of T's expansion, the pair (T,T) has the least coefficient
among ALL pairs (in-arborescence, out-arborescence with a common root).  The minimum over pairs is
computed exactly with Chu-Liu/Edmonds for directed weights w(u->v) = L_e0(offset(u,v)), every root
(no reversal property assumed; it fails here and is reported).
"""
from fractions import Fraction as F
from find_regular_group import Topo
from odometer_experiment import ps_loads, extend_to_switches


def rail(S, g, C_nv, C_rail, C_spine, spines=1):
    t = Topo(f"rail-optimized {S} servers x {g} GPUs, C_nv={C_nv}, C_rail={C_rail}, C_spine={C_spine}")
    rails = [t.node(("rail", i), False) for i in range(g)]
    sp = [t.node(("spine", j), False) for j in range(spines)]
    for r in rails:
        for x in sp:
            t.link(r, x, C_spine)
    gpu = {(i, s): t.node(("gpu", i, s)) for s in range(S) for i in range(g)}
    for s in range(S):
        nv = t.node(("nvswitch", s), False)
        for i in range(g):
            t.link(gpu[(i, s)], nv, C_nv)
            t.link(gpu[(i, s)], rails[i], C_rail)
    return t, gpu


def edmonds(nodes, root, w):
    """Cost of a minimum spanning arborescence directed away from root; w[(u,v)] = weight of u->v."""
    inw, pre = {}, {}
    for (u, v), c in w.items():
        if v == root or u == v:
            continue
        if v not in inw or c < inw[v]:
            inw[v], pre[v] = c, u
    seen, cycle = {}, None
    for v in nodes:
        if v == root or v in seen:
            continue
        x = v
        while x != root and x not in seen:
            seen[x] = v
            x = pre[x]
        if x != root and seen[x] == v:
            cyc, y = [x], pre[x]
            while y != x:
                cyc.append(y); y = pre[y]
            cycle = cyc
            break
    if cycle is None:
        return sum(inw.values())
    C = set(cycle)
    c = ("contracted", len(nodes), min(map(str, C)))
    nw = {}
    for (u, v), cost in w.items():
        if u in C and v in C:
            continue
        if v in C:
            key, val = (u, c), cost - inw[v]
        elif u in C:
            key, val = (c, v), cost
        else:
            key, val = (u, v), cost
        if key not in nw or val < nw[key]:
            nw[key] = val
    return sum(inw[v] for v in C) + edmonds([x for x in nodes if x not in C] + [c], root, nw)


def study(S, g, C_nv, C_rail, C_spine):
    t, gpu = rail(S, g, C_nv, C_rail, C_spine)
    n = S * g
    pos = {v: k for k, v in gpu.items()}
    act = lambda a, b: {v: gpu[((i + a) % g, (s + b) % S)] for (i, s), v in gpu.items()}
    for a, b in ((1, 0), (0, 1)):
        assert extend_to_switches(t, act(a, b)) is not None
    off = lambda u, v: ((pos[v][0] - pos[u][0]) % g, (pos[v][1] - pos[u][1]) % S)
    p = ps_loads(t)
    ranks = t.ranks()
    R_bad = sum(1 for (u, v), arcs in p.items() for (x, y), f in arcs.items() if p[(v, u)].get((y, x)) != f)
    L = {}
    for (u, v), arcs in p.items():
        for e, f in arcs.items():
            L.setdefault(e, {}); d = off(u, v); L[e][d] = L[e].get(d, 0) + f
    print(f"=== {t.name} (n={n}); reversal (R) violated on {R_bad} incidences")

    def value(tree):
        load = {}
        for a in range(g):
            for b in range(S):
                m = act(a, b)
                for u, v in tree:
                    for x, y in ((m[u], m[v]), (m[v], m[u])):
                        for e, f in p[(x, y)].items():
                            load[e] = load.get(e, 0) + f / n
        r = {e: load[e] / t.adj[e[0]][e[1]] for e in load}
        top = max(r.values())
        return 1 / top, [e for e in r if r[e] == top]

    def mst_cost(w):
        edges = sorted((w(u, v), u, v) for i, u in enumerate(ranks) for v in ranks[i + 1:])
        par = {r: r for r in ranks}
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        c = 0
        for ww, u, v in edges:
            if find(u) != find(v):
                par[find(u)] = find(v); c += ww
        return c

    trees = {
        "servers first (star in each server, then same-rail star of servers)":
            [(gpu[(0, s)], gpu[(i, s)]) for s in range(S) for i in range(1, g)] +
            [(gpu[(0, 0)], gpu[(0, s)]) for s in range(1, S)],
        "rails first (star of servers on each rail, then in-server star in server 0)":
            [(gpu[(i, 0)], gpu[(i, s)]) for i in range(g) for s in range(1, S)] +
            [(gpu[(0, 0)], gpu[(i, 0)]) for i in range(1, g)],
    }
    for name, T in trees.items():
        assert len(T) == n - 1
        mu, binding = value(T)
        kinds = sorted({"-".join(str(t.label[x][0]) if isinstance(t.label[x], tuple) else t.label[x] for x in e) for e in binding})
        e0 = binding[0]
        W = lambda u, v: L[e0].get(off(u, v), 0)
        own = sum(W(u, v) + W(v, u) for u, v in T)
        out_w = {(u, v): W(u, v) for u in ranks for v in ranks if u != v}
        in_w = {(u, v): W(v, u) for u in ranks for v in ranks if u != v}   # reversed: in-arborescence
        best = min(edmonds(ranks, r, in_w) + edmonds(ranks, r, out_w) for r in ranks)
        print(f"  {name}:\n    value {float(mu):.4f}; binding links {kinds}; pair (T,T) cost on that row {float(own):.4f}, "
              f"minimum over all pairs {float(best):.4f} -> certificate {'HOLDS (optimal)' if own == best else 'fails'}")


if __name__ == "__main__":
    study(4, 4, F(8), F(1), F(1))
    study(4, 4, F(8), F(1), F(4))
    study(4, 4, F(1, 2), F(1), F(4))
