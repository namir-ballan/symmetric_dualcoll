#!/usr/bin/env python3
"""
How many link classes does a clique inside a server get under the regular product group?
Two-level network: S servers of g GPUs, clique inside each server, every GPU linked to one shared
outside switch.  Group A = Z_g (GPU index, all servers at once) x Z_S (server index).
Counts (directed links): link classes of A, load classes of T44 (rows with equal capacity and
equal L_e), and classes after merging e with its reverse when M_e agrees (T46(a)).
Also the full automorphism group's classes, for comparison.  Computational evidence only.
"""
from fractions import Fraction as F
from intra_server_experiment import build
from odometer_experiment import ps_loads, extend_to_switches, classes_under


def study(S, g):
    t, gpu, h = build(S, g, "clique", F(4), F(1))
    n = S * g
    pos = {v: k for k, v in gpu.items()}
    shift = lambda a, b: {v: gpu[((i + a) % g, (s + b) % S)] for (i, s), v in gpu.items()}
    gens = [extend_to_switches(t, shift(1, 0)), extend_to_switches(t, shift(0, 1))]
    assert all(x is not None for x in gens)
    mA = classes_under(t, gens)
    # full group: add a transposition of two GPUs in server 0 and a swap of servers 0 and 1
    swap_gpu = {v: v for v in gpu.values()}
    swap_gpu[gpu[(0, 0)]], swap_gpu[gpu[(1, 0)]] = gpu[(1, 0)], gpu[(0, 0)]
    swap_srv = {v: gpu[(i, {0: 1, 1: 0}.get(s, s))] for (i, s), v in gpu.items()}
    extra = [extend_to_switches(t, swap_gpu), extend_to_switches(t, swap_srv)]
    mFull = classes_under(t, gens + [x for x in extra if x is not None])
    p = ps_loads(t)
    off = lambda u, v: ((pos[v][0] - pos[u][0]) % g, (pos[v][1] - pos[u][1]) % S)
    L = {}
    for (u, v), arcs in p.items():
        for e, f in arcs.items():
            L.setdefault(e, {}); d = off(u, v); L[e][d] = L[e].get(d, 0) + f
    kind = lambda e: "clique" if "top" not in (t.label[e[0]], t.label[e[1]]) else "outside"
    rows = {}
    for e, vec in L.items():
        rows.setdefault(kind(e), set()).add((t.adj[e[0]][e[1]], tuple(sorted(vec.items()))))
    neg = lambda d: ((-d[0]) % g, (-d[1]) % S)
    rowsM = {}
    for e, vec in L.items():
        M = {d: (vec.get(d, 0) + vec.get(neg(d), 0)) / 2 for d in set(vec) | {neg(d) for d in vec}}
        rowsM.setdefault(kind(e), set()).add((t.adj[e[0]][e[1]], tuple(sorted((d, x) for d, x in M.items() if x))))
    print(f"S={S} servers x g={g} GPUs (clique):  link classes under A = {mA} (full symmetry group: {mFull});  "
          f"load classes (T44): clique {len(rows['clique'])}, outside {len(rows['outside'])};  "
          f"after merging reverses (T46a): clique {len(rowsM['clique'])}, outside {len(rowsM['outside'])}")


if __name__ == "__main__":
    for S, g in ((4, 4), (4, 8), (3, 8)):
        study(S, g)
