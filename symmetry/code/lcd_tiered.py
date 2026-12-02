#!/usr/bin/env python3
"""
LCD repacking on tiered networks: how many trees it uses, and how that compares with the
fewest trees of an optimal packing.  Computational evidence only (the note has the proofs).

Model: PS (hop-count local equal next-hop spraying), symmetric pairs (T,T), as in T48.
Sections (python3 lcd_tiered.py [1] [2] [3]):
 1. Under the digit shifts A = Z_{k_1} x ... x Z_{k_L}: D_P of the hierarchical tree with a star in
    every unit (n/gcd(n,2)) and its bottleneck bound 1/omega (n/2); a hierarchical tree with a path in
    every unit for contrast; random pairs always give D_P in {n/2, n}.
 2. Full-bisection networks (single switch, leaf-spine, fat-tree, all host links C = 1): T21's path
    plus double star (rates (n-2)/(2(n-1)) and 1/(n-1)) reaches the NIC bound n/(2(n-1)), for random
    rank orders, so 2 trees are optimal there while LCD needs n/2.
 3. S servers x g GPUs, NVLink switch inside, NIC hop to one outside switch, C_net = 1,
    C_nv = n/(S-1): N* = n/gcd(n, 2(S-1)) equal-rate pairs reach OPT = n/(2(S-1)) (LCD: n/2).
"""
import sys, random, itertools
from fractions import Fraction as F
from math import gcd
from functools import reduce

from find_regular_group import Topo, fattree
from odometer_experiment import ps_loads
from intra_server_experiment2 import nvswitch_nic


def lcm(a, b):
    return a * b // gcd(a, b)


# ---------------------------------------------------------------- section 1: counts under A
def ranks_of(k):
    return list(itertools.product(*[range(x) for x in k]))


def sub(u, v, k):
    return tuple((b - a) % m for a, b, m in zip(u, v, k))


def star_every_unit(k):
    """Level j (1-based) joins the k_j sub-units of every level-j unit by a star at sub-unit 0;
    the joined ranks are the sub-units' roots (all digits below j equal to 0)."""
    L, links = len(k), []
    for j in range(1, L + 1):
        higher = list(itertools.product(*[range(x) for x in k[j:]]))
        for hi in higher:
            root0 = (0,) * (j - 1) + (0,) + hi
            for t in range(1, k[j - 1]):
                links.append((root0, (0,) * (j - 1) + (t,) + hi))
    return links


def path_every_unit(k):
    L, links = len(k), []
    for j in range(1, L + 1):
        for hi in itertools.product(*[range(x) for x in k[j:]]):
            for t in range(1, k[j - 1]):
                links.append(((0,) * (j - 1) + (t - 1,) + hi, (0,) * (j - 1) + (t,) + hi))
    return links


def is_spanning_tree(links, R):
    par = {r: r for r in R}
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for u, v in links:
        a, b = f(u), f(v)
        if a == b:
            return False
        par[a] = b
    return len(links) == len(R) - 1


def D_and_beta(arcs, k):
    """arcs: list of ordered rank pairs of a pair P (2(n-1) of them).  Classes C_delta, size n.
    Returns D_P = lcd of nu_delta/n and 1/beta where beta = max-min spanning tree of max(y_uv, y_vu)."""
    R = ranks_of(k); n = len(R)
    nu = {}
    for u, v in arcs:
        d = sub(u, v, k); nu[d] = nu.get(d, 0) + 1
    D = reduce(lcm, (n // gcd(n, c) for c in nu.values()), 1)
    y = {d: F(c, n) for d, c in nu.items()}
    w = lambda u, v: max(y.get(sub(u, v, k), 0), y.get(sub(v, u, k), 0))
    edges = sorted(((w(u, v), u, v) for i, u in enumerate(R) for v in R[i + 1:] if w(u, v) > 0), reverse=True)
    par = {r: r for r in R}
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    m, cnt = None, 0
    for ww, u, v in edges:
        if f(u) != f(v):
            par[f(u)] = f(v); m = ww; cnt += 1
    assert cnt == n - 1
    return D, 1 / m


def sym_arcs(links):
    return [(u, v) for u, v in links] + [(v, u) for u, v in links]


def random_tree(R, rng):
    """random spanning tree (random Pruefer-like attachment)"""
    order = R[:]; rng.shuffle(order)
    return [(order[i], order[rng.randrange(i)]) for i in range(1, len(order))]


def section1():
    print("=== 1. LCD count under the digit shifts (PS, symmetric pairs (T,T))")
    cases = [(4,), (5,), (6,), (8,), (2, 2), (2, 3), (3, 2), (3, 3), (4, 4), (2, 2, 4), (2, 2, 2),
             (4, 2, 4), (3, 5), (2, 3, 5), (4, 3), (8, 4), (8, 5), (3, 3, 3), (2, 2, 6)]
    for k in cases:
        R = ranks_of(k); n = len(R)
        st, pa = star_every_unit(k), path_every_unit(k)
        assert is_spanning_tree(st, R) and is_spanning_tree(pa, R)
        Ds, bs = D_and_beta(sym_arcs(st), k)
        Dp, bp = D_and_beta(sym_arcs(pa), k)
        ok = Ds == n // gcd(n, 2) and bs == F(n, 2)
        print(f"  digits {k} (n={n}): star in every unit D_P={Ds}, 1/beta={bs}  [{'= n/gcd(n,2), n/2' if ok else 'UNEXPECTED'}]; "
              f"path in every unit D_P={Dp}, 1/beta={bp}")
        assert ok
    rng = random.Random(1)
    seen = {}
    for k in [(4, 4), (2, 3), (2, 2, 2), (3, 3), (2, 2, 4), (6,), (4, 3)]:
        R = ranks_of(k); n = len(R)
        vals = set()
        for _ in range(300):
            T1 = random_tree(R, rng)
            if rng.random() < 0.5:
                arcs = sym_arcs(T1)                      # symmetric pair (T,T)
            else:
                T2 = random_tree(R, rng)                 # arbitrary pair: undirected trees, any orientation
                arcs = [(u, v) if rng.random() < .5 else (v, u) for u, v in T1] + \
                       [(u, v) if rng.random() < .5 else (v, u) for u, v in T2]
            vals.add(D_and_beta(arcs, k)[0])
        seen[k] = sorted(vals)
        assert vals <= {n // 2, n} if n % 2 == 0 else vals == {n}
    print("  random pairs and arc sets with 2(n-1) arcs, 300 each: D_P values", seen, "(always n/2 or n)")


# ---------------------------------------------------------------- section 2: full bisection
def single_switch(n):
    t = Topo(f"single switch n={n}")
    s = t.node("sw", False)
    for i in range(n):
        t.link(t.node(("host", i)), s, 1)
    return t


def leaf_spine(leaves, hosts, spines, c_up):
    t = Topo(f"leaf-spine {leaves} leaves x {hosts} hosts, {spines} spines, uplink {c_up}")
    sp = [t.node(("spine", s), False) for s in range(spines)]
    for l in range(leaves):
        lf = t.node(("leaf", l), False)
        for s in sp:
            t.link(lf, s, c_up)
        for x in range(hosts):
            t.link(t.node(("host", l, x)), lf, 1)
    return t


def pair_loads(p, packing):
    load = {}
    for links, rate in packing:
        for u, v in links:
            for a, b in ((u, v), (v, u)):
                for e, f in p[(a, b)].items():
                    load[e] = load.get(e, 0) + rate * f
    return load


def max_ratio(t, load):
    return max(load[e] / t.adj[e[0]][e[1]] for e in load)


def t21_packing(order):
    n = len(order)
    path = [(order[i], order[i + 1]) for i in range(n - 1)]
    a, b = order[0], order[-1]
    rest = order[1:-1]
    ds = [(a, b)] + [(a, x) for x in rest[: (n - 2) // 2]] + [(b, x) for x in rest[(n - 2) // 2:]]
    return [(path, F(n - 2, 2 * (n - 1))), (ds, F(1, n - 1))]


def section2():
    print("=== 2. Full-bisection networks: two trees (T21) reach the NIC bound n/(2(n-1))")
    rng = random.Random(7)
    nets = [single_switch(6), single_switch(10), leaf_spine(4, 4, 4, 1), leaf_spine(3, 4, 2, 2),
            fattree(4), fattree(6)]
    for t in nets:
        R = t.ranks(); n = len(R)
        p = ps_loads(t)
        worst = F(0)
        orders = [R[:]] + [rng.sample(R, n) for _ in range(5)]
        for order in orders:
            pk = t21_packing(order)
            assert all(is_spanning_tree(l, R) for l, _ in pk)
            load = pair_loads(p, pk)
            r = max_ratio(t, load)
            worst = max(worst, r)
            nic = [load.get((u, next(iter(t.adj[u]))), 0) for u in R]
            assert all(x == 1 for x in nic), "NIC uplinks should be exactly saturated"
        value = F(n, 2 * (n - 1))
        print(f"  {t.name} (n={n}): value {value} = n/(2(n-1)); max load/capacity over 6 rank orders {worst} "
              f"-> {'feasible, so 2 trees are optimal' if worst <= 1 else 'INFEASIBLE'}; LCD needs n/2 = {n // 2}")
        assert worst <= 1


# ---------------------------------------------------------------- section 3: servers
def server_trees(S, N):
    """N spanning trees of K_S (lists of server pairs) whose degrees add up to 2N(S-1)/S at every server."""
    assert (2 * N) % S == 0
    out = []
    if N % S == 0:
        for _ in range(N // S):
            for c in range(S):
                out.append([(c, x) for x in range(S) if x != c])
    else:
        assert S % 2 == 0 and (N // (S // 2)) % 2 == 1 and N % (S // 2) == 0
        for _ in range(N // (S // 2)):
            for i in range(S // 2):            # zigzag Hamiltonian paths decompose K_S
                seq = [i]
                for j in range(1, S):
                    seq.append((i + (j + 1) // 2) % S if j % 2 else (i - j // 2) % S)
                out.append([(seq[j], seq[j + 1]) for j in range(S - 1)])
    deg = [0] * S
    for T in out:
        for a, b in T:
            deg[a] += 1; deg[b] += 1
    assert len(set(deg)) == 1 and len(out) == N
    return out


def section3():
    print("=== 3. S servers x g GPUs, NVLink switch + NIC hop, C_net = 1, C_nv = n/(S-1)")
    for S, g in [(3, 4), (4, 4), (3, 8), (5, 8), (2, 4), (4, 6)]:
        n = S * g
        OPT = F(n, 2 * (S - 1))
        Nstar = n // gcd(n, 2 * (S - 1))
        t, gpu, _ = nvswitch_nic(S, g, F(n, S - 1), F(1))
        p = ps_loads(t)
        R = t.ranks()
        sts = server_trees(S, Nstar)
        nxt = {s: 0 for s in range(S)}                 # round-robin endpoint assignment inside servers
        packing = []
        for idx, T in enumerate(sts):
            links = []
            for a, b in T:
                ua = gpu[(nxt[a] % g, a)]; nxt[a] += 1
                ub = gpu[(nxt[b] % g, b)]; nxt[b] += 1
                links.append((ua, ub))
            for s in range(S):                       # a path through the server, rotated per tree
                order = [gpu[((idx + i) % g, s)] for i in range(g)]
                links += [(order[i], order[i + 1]) for i in range(g - 1)]
            assert is_spanning_tree(links, R)
            packing.append((links, OPT / Nstar))
        load = pair_loads(p, packing)
        r = max_ratio(t, load)
        nic_up = {u: load.get((u, [w for w in t.adj[u] if t.label[w][0] == "nic"][0]), 0) for u in R}
        sat = all(x == 1 for x in nic_up.values())
        k = (g, S)
        D_lcd = D_and_beta(sym_arcs(star_every_unit(k)), k)[0]
        cover = -(-n // (2 * (S - 1)))
        print(f"  S={S}, g={g} (n={n}): OPT = n/(2(S-1)) = {OPT}; {Nstar} equal-rate pairs at rate {OPT / Nstar}: "
              f"max load/capacity {r}, every NIC uplink saturated: {sat}; "
              f"LCD (star in every unit) = {D_lcd}; any-rate lower bound ceil(n/(2(S-1))) = {cover}")
        assert r <= 1 and sat


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3"]
    if "1" in which:
        section1()
    if "2" in which:
        section2()
    if "3" in which:
        section3()
