#!/usr/bin/env python3
"""
Candidate definition of tiered ("copies of a unit + a connector that is symmetric under shifting
the copies and under applying the unit's own symmetries to all copies at once").
Checks, for several networks described as such recursions, whether
  (shift)    the copy shift at each level, and
  (diagonal) each generator of the unit's group applied to all copies simultaneously, and
  (single)   the same generator applied to ONE copy only (the old odometer condition)
extend to automorphisms.  Then the fixed-T48 certificate on a 3-level rail-optimized network.
Computational evidence only.
"""
from fractions import Fraction as F
from find_regular_group import Topo, fattree, torus, hypercube, dragonfly
from odometer_experiment import ps_loads, extend_to_switches
from rail_t48_experiment import edmonds


def superpod(U, S, g, C_nv=8, C_leaf=1, C_spine=1, spines=2):
    """U scalable units; each: S servers (g GPUs + NVLink switch) and g rail leaves; spines linked to every leaf."""
    t = Topo(f"rail-optimized, {U} units x {S} servers x {g} GPUs, {spines} spines")
    sp = [t.node(("spine", j), False) for j in range(spines)]
    gpu = {}
    for u in range(U):
        leaves = [t.node(("leaf", i, u), False) for i in range(g)]
        for lf in leaves:
            for x in sp:
                t.link(lf, x, C_spine)
        for s in range(S):
            nv = t.node(("nvswitch", s, u), False)
            for i in range(g):
                v = t.node(("gpu", i, s, u))
                gpu[(i, s, u)] = v
                t.link(v, nv, C_nv)
                t.link(v, leaves[i], C_leaf)
    return t, gpu


def check(name, t, coords, dims):
    """coords: rank -> digit tuple (x_1..x_L), dims: (k_1..k_L). Reports shift/diagonal/single for each level."""
    inv = {c: v for v, c in coords.items()}
    L = len(dims)
    out = []
    for lev in range(L):
        def mp(single):
            m = {}
            for v, c in coords.items():
                c2 = list(c)
                if single and any(c[j] != 0 for j in range(lev + 1, L)):
                    m[v] = v; continue            # only the copy with all higher digits 0 moves
                c2[lev] = (c[lev] + 1) % dims[lev]
                m[v] = inv[tuple(c2)]
            return m
        diag = extend_to_switches(t, mp(False)) is not None
        single = extend_to_switches(t, mp(True)) is not None if lev < L - 1 else None
        out.append((lev + 1, diag, single))
    s = ", ".join(f"level {l}: all copies {'yes' if d else 'NO'}" + ("" if o is None else f" / one copy {'yes' if o else 'no'}")
                  for l, d, o in out)
    print(f"  {name:52s} {s}")


if __name__ == "__main__":
    print("=== shift a digit in every unit at once (diagonal) vs in one unit only (old odometer condition)")
    t = fattree(4)
    coords = {v: (l[3], l[2], l[1]) for v, l in enumerate(t.label) if l[0] == "host"}
    check("fat-tree k=4 (host, edge, pod)", t, coords, (2, 2, 4))
    t, gpu = superpod(2, 3, 4)
    check("rail-optimized 2 units x 3 servers x 4 GPUs", t, {v: k for k, v in gpu.items()}, (4, 3, 2))
    t = torus((4, 4))
    check("torus 4x4 (x, y)", t, {v: l for v, l in enumerate(t.label)}, (4, 4))
    t = hypercube(3)
    check("hypercube d=3 (bits)", t, {v: tuple((l >> b) & 1 for b in range(3)) for v, l in enumerate(t.label)}, (2, 2, 2))
    t = dragonfly(2, 1, 1)
    coords = {v: (l[2], l[1]) for v, l in enumerate(t.label) if l[0] == "host"}
    check("dragonfly a=2 h=1 p=1 (router, group)", t, coords, (2, 3))

    print("=== fixed T48 certificate, 3-level rail-optimized (2 units x 3 servers x 4 GPUs), product group")
    for C_nv in (F(8), F(1, 2)):
        t, gpu = superpod(2, 3, 4, C_nv=C_nv)
        U, S, g = 2, 3, 4
        n = U * S * g
        pos = {v: k for k, v in gpu.items()}
        act = lambda a, b, c: {v: gpu[((i + a) % g, (s + b) % S, (u + c) % U)] for (i, s, u), v in gpu.items()}
        off = lambda x, y: tuple((pos[y][j] - pos[x][j]) % m for j, m in enumerate((g, S, U)))
        p = ps_loads(t)
        ranks = t.ranks()
        Lv = {}
        for (x, y), arcs in p.items():
            for e, f in arcs.items():
                Lv.setdefault(e, {}); d = off(x, y); Lv[e][d] = Lv[e].get(d, 0) + f
        T = [(gpu[(0, s, u)], gpu[(i, s, u)]) for u in range(U) for s in range(S) for i in range(1, g)] + \
            [(gpu[(0, 0, u)], gpu[(0, s, u)]) for u in range(U) for s in range(1, S)] + \
            [(gpu[(0, 0, 0)], gpu[(0, 0, u)]) for u in range(1, U)]
        assert len(T) == n - 1
        load = {}
        for a in range(g):
            for b in range(S):
                for c in range(U):
                    m = act(a, b, c)
                    for x, y in T:
                        for xx, yy in ((m[x], m[y]), (m[y], m[x])):
                            for e, f in p[(xx, yy)].items():
                                load[e] = load.get(e, 0) + f / n
        r = {e: load[e] / t.adj[e[0]][e[1]] for e in load}
        top = max(r.values())
        binding = [e for e in r if r[e] == top]
        kinds = sorted({"-".join(t.label[z][0] if isinstance(t.label[z], tuple) else t.label[z] for z in e) for e in binding})
        e0 = binding[0]
        W = lambda x, y: Lv[e0].get(off(x, y), 0)
        own = sum(W(x, y) + W(y, x) for x, y in T)
        best = min(edmonds(ranks, rt, {(x, y): W(y, x) for x in ranks for y in ranks if x != y}) +
                   edmonds(ranks, rt, {(x, y): W(x, y) for x in ranks for y in ranks if x != y}) for rt in ranks[:4])
        print(f"  C_nv={C_nv}: value {float(1/top):.4f}; binding {kinds}; (T,T) cost on that row {float(own):.4f}, "
              f"minimum over all pairs {float(best):.4f} -> certificate {'HOLDS (optimal)' if own == best else 'fails'}")


if __name__ == "__main__":
    from find_regular_group import hyperx, leafspine, star
    print("=== more examples")
    t = hyperx(3, 4, 2)
    coords = {v: (l[3], l[2], l[1]) for v, l in enumerate(t.label) if l[0] == "host"}
    check("HyperX 3x4, 2 hosts/switch (host, column, row)", t, coords, (2, 4, 3))
    t = leafspine(4, 2, 3)
    coords = {v: (l[2], l[1]) for v, l in enumerate(t.label) if l[0] == "host"}
    check("leaf-spine 4 leaves x 3 hosts (host, leaf)", t, coords, (3, 4))
    t = star(6)
    coords = {v: (l,) for v, l in enumerate(t.label) if l != "sw"}
    check("single switch n=6", t, coords, (6,))
