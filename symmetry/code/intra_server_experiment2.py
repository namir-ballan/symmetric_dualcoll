#!/usr/bin/env python3
"""
Follow-ups to intra_server_experiment.py (computational evidence only).
 1. NVLink switch, with a NIC node between every GPU and the outside switch, so that hop-count
    spraying keeps intra-server flows on NVLink (2 hops) instead of the outside (4 hops).
 2. Rail-optimized: GPU i of every server is linked to rail switch i (not one shared switch).
    Is the odometer (either digit order) induced by an automorphism?
"""
from fractions import Fraction as F
from find_regular_group import Topo, Grower
from odometer_experiment import ps_loads, extend_to_switches
from intra_server_experiment import expanded_load, best_mix


def nvswitch_nic(S, g, C_nv, C_net):
    t = Topo(f"{S} servers x {g} GPUs, NVLink switch + NIC, C_nv={C_nv}, C_net={C_net}")
    top = t.node("top", False)
    gpu = {(i, s): t.node(("gpu", i, s)) for s in range(S) for i in range(g)}
    for s in range(S):
        nv = t.node(("nvswitch", s), False)
        for i in range(g):
            t.link(gpu[(i, s)], nv, C_nv)
            nic = t.node(("nic", i, s), False)
            t.link(gpu[(i, s)], nic, C_net)
            t.link(nic, top, C_net)
    h = {v: (gpu[(i, s + 1)] if s < S - 1 else gpu[((i + 1) % g, 0)]) for (i, s), v in gpu.items()}
    return t, gpu, h


def rail(S, g):
    t = Topo(f"rail-optimized {S} servers x {g} GPUs")
    rails = [t.node(("rail", i), False) for i in range(g)]
    spine = t.node("spine", False)
    for r in rails:
        t.link(r, spine)
    gpu = {(i, s): t.node(("gpu", i, s)) for s in range(S) for i in range(g)}
    for s in range(S):
        nv = t.node(("nvswitch", s), False)
        for i in range(g):
            t.link(gpu[(i, s)], nv, 4)
            t.link(gpu[(i, s)], rails[i])
    return t, gpu


if __name__ == "__main__":
    S, g = 4, 4
    n = S * g
    for C_nv in (F(18), F(3), F(1)):
        t, gpu, h = nvswitch_nic(S, g, C_nv, F(1))
        assert extend_to_switches(t, h) is not None
        p = ps_loads(t)
        star_in = [(gpu[(0, s)], gpu[(i, s)]) for s in range(S) for i in range(1, g)] + \
                  [(gpu[(0, 0)], gpu[(0, s)]) for s in range(1, S)]
        no_in = [(gpu[(0, 0)], gpu[(i, s)]) for s in range(1, S) for i in range(g)] + \
                [(gpu[(0, 1)], gpu[(i, 0)]) for i in range(1, g)]
        A, B = expanded_load(t, h, p, star_in), expanded_load(t, h, p, no_in)
        val = lambda X: 1 / max(X[e] / t.adj[e[0]][e[1]] for e in X)
        leak = sum(f for (u, v), arcs in p.items() for (a, b), f in arcs.items()
                   if t.label[u][2] == t.label[v][2] and "nic" in (str(t.label[a]) + str(t.label[b])))
        vm, r = best_mix(t, (A, B))
        f1 = F(n, 2 * (S - 1)); f2 = F(n) * (1 + C_nv) / (2 * (n - 1))
        print(f"=== {t.name}: intra-server flow on NICs = {leak};  hierarchical {float(val(A)):.4f}, "
              f"best mix {float(vm):.4f} (weight {float(r):.3f});  bounds {float(f1):.4f}, {float(f2):.4f};  "
              f"threshold C_nv >= S(g-1)/(S-1) C_net = {S*(g-1)/(S-1):.2f}")
    t, gpu = rail(4, 4)
    for name, h in (("GPU index lowest digit", {v: (gpu[(i, s + 1)] if s < 3 else gpu[((i + 1) % 4, 0)]) for (i, s), v in gpu.items()}),
                    ("server lowest digit", {v: (gpu[(i + 1, s)] if i < 3 else gpu[(0, (s + 1) % 4)]) for (i, s), v in gpu.items()})):
        print(f"=== {t.name}, odometer with {name}: induced by an automorphism: {extend_to_switches(t, h) is not None}")
    gr = Grower(t); gr.grow()
    print(f"    group search instead: |A| = {len(gr.elems)} of {len(gr.ranks)}, verified {gr.verify()}, "
          f"commutative {gr.is_abelian()}, cycle factors {[k for _, k, _ in gr.log]}, link classes {gr.link_classes()}")
