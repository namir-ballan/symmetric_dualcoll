#!/usr/bin/env python3
"""
Several AllReduce sets that a symmetry group H maps onto each other (T60-T62).  Evidence, not proof.

Columns are symmetric PS pairs (T,T) on one set (any H-invariant family of columns works the same).
For each example:
 1. full LP over the trees of every set: max total and max slowest set; T60 says OPT_min = OPT_sum/K;
 2. reduced LP: trees on the reference set R_1 only, one row per link class of H (T61); its optimum
    should be OPT_sum, and its expansion over H feasible with OPT_sum/K for every set;
 3. LCD for several sets (T62): for each representative T on R_1 whose class alone reaches OPT_sum,
    D = least common denominator of the class load of T under H_1 (the symmetries mapping R_1 to
    itself), D trees packed on R_1, copied to every set i by one symmetry h_i with h_i(R_1) = R_i.
    Check that the K*D trees at rate OPT_sum/(K*D) put exactly the expansion's load on every physical
    link and on every logical link of every set.
Usage: python3 multi_ar.py
"""
import itertools
from fractions import Fraction as F
from collections import defaultdict

import numpy as np
from scipy.optimize import linprog

from find_regular_group import Topo, fattree
from odometer_experiment import ps_loads, extend_to_switches
from lcd_core import group_closure, orbits, lcd, pack_spanning_trees

TOL = 1e-9


def spanning_trees(nodes):
    """all labelled spanning trees on `nodes` (Pruefer sequences)"""
    k = len(nodes)
    if k == 2:
        yield (tuple(sorted(nodes)),)
        return
    for seq in itertools.product(range(k), repeat=k - 2):
        deg = [1] * k
        for x in seq:
            deg[x] += 1
        edges = []
        for x in seq:
            leaf = min(i for i in range(k) if deg[i] == 1)
            edges.append((leaf, x)); deg[leaf] -= 1; deg[x] -= 1
        u, v = [i for i in range(k) if deg[i] == 1]
        edges.append((u, v))
        yield tuple(sorted(tuple(sorted((nodes[a], nodes[b]))) for a, b in edges))


def pair_load(p, T):
    """physical load of the symmetric pair (T,T) at rate 1: dict arc -> Fraction"""
    load = defaultdict(F)
    for u, v in T:
        for a, b in ((u, v), (v, u)):
            for e, f in p[(a, b)].items():
                load[e] += f
    return load


def study(name, t, sets, rank_gens):
    print(f"=== {name}")
    K = len(sets)
    arcs = t.arcs()
    cap = {e: F(t.adj[e[0]][e[1]]) for e in arcs}
    p = ps_loads(t)
    # group H: extend every rank map to an automorphism, close
    gens = []
    for rg in rank_gens:
        s = extend_to_switches(t, rg)
        assert s is not None, "rank map is not induced by an automorphism"
        gens.append(tuple(s))
    H = group_closure(gens)
    setidx = {frozenset(S): i for i, S in enumerate(sets)}
    def pi(h, i):
        return setidx[frozenset(h[x] for x in sets[i])]
    for h in H:                      # H maps sets to sets
        for i in range(K):
            pi(h, i)
    assert len({pi(h, 0) for h in H}) == K, "H is not transitive on the sets"
    H1 = [h for h in H if pi(h, 0) == 0]
    cid, sizes = orbits(arcs, gens, lambda g, a: (g[a[0]], g[a[1]]))
    m_H = len(sizes)
    # columns
    cols = []                        # (set index, tree, load dict)
    for i, S in enumerate(sets):
        for T in spanning_trees(sorted(S)):
            cols.append((i, T, pair_load(p, T)))
    aidx = {e: k for k, e in enumerate(arcs)}
    A = np.zeros((len(arcs), len(cols)))
    for j, (_, _, ld) in enumerate(cols):
        for e, f in ld.items():
            A[aidx[e], j] = float(f)
    b = np.array([float(cap[e]) for e in arcs])
    r_sum = linprog(-np.ones(len(cols)), A_ub=A, b_ub=b, bounds=(0, None), method="highs")
    opt_sum = -r_sum.fun
    # max slowest set: variables (lambda, t)
    nc = len(cols)
    A2 = np.zeros((len(arcs) + K, nc + 1)); A2[:len(arcs), :nc] = A
    for j, (i, _, _) in enumerate(cols):
        A2[len(arcs) + i, j] = -1.0
    A2[len(arcs):, nc] = 1.0
    b2 = np.concatenate([b, np.zeros(K)])
    c2 = np.zeros(nc + 1); c2[nc] = -1.0
    r_min = linprog(c2, A_ub=A2, b_ub=b2, bounds=(0, None), method="highs")
    opt_min = -r_min.fun
    per_set_of_sum = [sum(r_sum.x[j] for j, c in enumerate(cols) if c[0] == i) for i in range(K)]
    print(f"  K={K} sets of {len(sets[0])} ranks, |H|={len(H)}, |H_1|={len(H1)}, link classes m_H={m_H}, "
          f"columns {nc}")
    print(f"  full LP: OPT_sum={opt_sum:.6f}, OPT_min={opt_min:.6f}, K*OPT_min={K * opt_min:.6f} "
          f"[{'equal' if abs(K * opt_min - opt_sum) < 1e-7 else 'DIFFERENT'}]; the solver's max-total optimum "
          f"gives the sets {', '.join(f'{x:.4f}' for x in per_set_of_sum)}")
    assert abs(K * opt_min - opt_sum) < 1e-7
    # reduced LP on the reference set
    ref = [j for j, c in enumerate(cols) if c[0] == 0]
    Abar = {}
    for j in ref:
        row = defaultdict(F)
        for e, f in cols[j][2].items():
            row[cid[e]] += f
        Abar[j] = row
    classes = sorted(sizes)
    cap_o = {}
    for e in arcs:
        cap_o.setdefault(cid[e], cap[e])
        assert cap_o[cid[e]] == cap[e]
    Ar = np.array([[float(Abar[j].get(o, 0)) for j in ref] for o in classes])
    br = np.array([float(sizes[o] * cap_o[o]) for o in classes])
    r_red = linprog(-np.ones(len(ref)), A_ub=Ar, b_ub=br, bounds=(0, None), method="highs")
    opt_red = -r_red.fun
    # expansion of the reduced optimum
    load = defaultdict(float); per_set = [0.0] * K
    for jj, j in enumerate(ref):
        w = r_red.x[jj]
        if w < 1e-12:
            continue
        T = cols[j][1]
        for h in H:
            hT = tuple(sorted(tuple(sorted((h[u], h[v]))) for u, v in T))
            per_set[pi(h, 0)] += w / len(H)
            for e, f in pair_load(p, hT).items():
                load[e] += w / len(H) * float(f)
    over = max(load[e] / float(cap[e]) for e in load)
    print(f"  reduced LP (trees on R_1 only, {len(classes)} rows): OPT={opt_red:.6f} "
          f"[{'= OPT_sum' if abs(opt_red - opt_sum) < 1e-7 else 'DIFFERENT'}]; expansion: max load/capacity "
          f"{over:.6f}, per set {', '.join(f'{x:.4f}' for x in per_set)} (OPT_sum/K = {opt_sum / K:.4f})")
    assert abs(opt_red - opt_sum) < 1e-7 and over < 1 + 1e-7
    assert all(abs(x - opt_sum / K) < 1e-7 for x in per_set)
    # single-class optima and LCD for several sets
    singles = []
    for j in ref:
        v = min(F(sizes[o]) * cap_o[o] / a for o, a in Abar[j].items() if a > 0)
        if abs(float(v) - opt_sum) < 1e-9:
            singles.append((j, v))
    print(f"  representatives on R_1 whose class alone is optimal: {len(singles)} of {len(ref)}")
    R1 = sorted(sets[0]); loc = {x: k for k, x in enumerate(R1)}
    pairs1 = [tuple(sorted((a, b))) for a, b in itertools.combinations(R1, 2)]
    pcid, psizes = orbits(pairs1, H1, lambda h, e: tuple(sorted((h[e[0]], h[e[1]]))))
    hmap = {}
    for h in H:
        hmap.setdefault(pi(h, 0), h)
    shown = 0
    stats = defaultdict(int)
    for j, v in singles:
        T = cols[j][1]
        nu = defaultdict(int)
        for e in T:
            nu[pcid[e]] += 1
        y = {e: F(nu[pcid[e]], psizes[pcid[e]]) for e in pairs1 if nu.get(pcid[e], 0)}
        D = lcd(y)
        mult = {(loc[a], loc[b]): int(D * y[(a, b)]) for (a, b) in y}
        packed = pack_spanning_trees(len(R1), mult, D)
        assert packed is not None
        trees1 = [tuple(sorted(tuple(sorted((R1[a], R1[b]))) for a, b in tr)) for tr in packed]
        cover = []
        for i in range(K):
            h = hmap[i]
            cover += [tuple(sorted(tuple(sorted((h[u], h[v]))) for u, v in tr)) for tr in trees1]
        rate = v / (K * D)
        got = defaultdict(F)
        for tr in cover:
            for e, f in pair_load(p, tr).items():
                got[e] += rate * f
        want = defaultdict(F)            # exact expansion of the class at total rate v
        logical_want = defaultdict(F); logical_got = defaultdict(F)
        for h in H:
            hT = tuple(sorted(tuple(sorted((h[u], h[w]))) for u, w in T))
            for e, f in pair_load(p, hT).items():
                want[e] += v / len(H) * f
            for e in hT:
                logical_want[(pi(h, 0), e)] += v / len(H)
        for i in range(K):
            for tr in cover[i * D:(i + 1) * D]:
                for e in tr:
                    logical_got[(i, e)] += rate
        exact = all(got[e] == want[e] for e in set(got) | set(want))
        exact_logical = all(logical_got[x] == logical_want[x] for x in set(logical_got) | set(logical_want))
        assert exact and exact_logical
        cls = len({tuple(sorted(tuple(sorted((h[u], h[w]))) for u, w in T)) for h in H})
        stats[(D, cls)] += 1
        if shown < 3:
            print(f"    T={T}: D(H_1)={D}, so {K}x{D}={K * D} equal-rate trees at rate {rate} "
                  f"(class size |H.T|={cls}); physical and per-set logical loads equal the expansion exactly")
            shown += 1
    print("  all single-class optima, (D under H_1, class size) -> count:",
          dict(sorted(stats.items())), "; every cover exact")


def rails(S, g, C_up, C_nv, full=False):
    """S servers x g GPUs, an NVLink switch per server, one uplink per server to a core switch.
    AllReduce sets: the rails (GPU j of every server)."""
    t = Topo(f"{S} servers x {g} GPUs, one uplink per server (C_up={C_up}), C_nv={C_nv}")
    core = t.node("core", False)
    gpu = {}
    for s in range(S):
        nv = t.node(("nvswitch", s), False)
        t.link(nv, core, C_up)
        for j in range(g):
            gpu[(j, s)] = t.node(("gpu", j, s))
            t.link(gpu[(j, s)], nv, C_nv)
    sets = [[gpu[(j, s)] for s in range(S)] for j in range(g)]
    rot_j = {gpu[(j, s)]: gpu[((j + 1) % g, s)] for j in range(g) for s in range(S)}
    rot_s = {gpu[(j, s)]: gpu[(j, (s + 1) % S)] for j in range(g) for s in range(S)}
    gens = [rot_j, rot_s]
    if full:
        gens.append({gpu[(j, s)]: gpu[({0: 1, 1: 0}.get(j, j), s)] for j in range(g) for s in range(S)})
        gens.append({gpu[(j, s)]: gpu[(j, {0: 1, 1: 0}.get(s, s))] for j in range(g) for s in range(S)})
    return t, sets, gens


def fattree_positions(core_cap):
    """4-ary fat-tree, AllReduce sets = hosts with the same (edge switch, port) position in every pod."""
    t = fattree(4, caps=(1, 1, core_cap))
    t.name = f"4-ary fat-tree, core links {core_cap}, sets = same position in every pod"
    host = {t.label[v][1:]: v for v in t.ranks()}      # (pod, edge, port) -> node
    sets = [[host[(p, e, x)] for p in range(4)] for e in range(2) for x in range(2)]
    rot_p = {host[(p, e, x)]: host[((p + 1) % 4, e, x)] for p in range(4) for e in range(2) for x in range(2)}
    flip_x = {host[(p, e, x)]: host[(p, e, 1 - x)] for p in range(4) for e in range(2) for x in range(2)}
    flip_e = {host[(p, e, x)]: host[(p, 1 - e, x)] for p in range(4) for e in range(2) for x in range(2)}
    return t, sets, [rot_p, flip_x, flip_e]


def windows(n, w):
    """single switch, n ranks, overlapping sets = cyclic windows of w consecutive ranks; dihedral H."""
    t = Topo(f"single switch, n={n}, sets = cyclic windows of {w} ranks (overlapping)")
    sw = t.node("sw", False)
    r = [t.node(("r", i)) for i in range(n)]
    for x in r:
        t.link(x, sw, 1)
    sets = [[r[(i + k) % n] for k in range(w)] for i in range(n)]
    rot = {r[i]: r[(i + 1) % n] for i in range(n)}
    refl = {r[i]: r[(-i) % n] for i in range(n)}
    return t, sets, [rot, refl]


if __name__ == "__main__":
    for args in [rails(4, 3, F(1), F(4)), rails(4, 4, F(1), F(4)), rails(4, 3, F(1), F(4), full=True),
                 fattree_positions(F(1, 4)), fattree_positions(F(1)), windows(6, 4), windows(7, 3)]:
        t, sets, gens = args
        study(t.name, t, sets, gens)
