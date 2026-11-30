#!/usr/bin/env python3
"""
O(n) trees on tiered topologies: the type-count LP.  Computational evidence only.

Ranks are digit vectors, A = product of the digit groups acting digit-wise (every generator is
checked to be an automorphism).  A partition of the nonzero offsets into r symmetric "types" is
given (levels, or support patterns).  Links are grouped into blocks of equal capacity (single
links, except that the direct links inside a level-1 unit form one block).  Then

  V = max over y in Q of  min_block  n C_b / (2 sum_i y_i phi_b(i)),

where Q = conv{type counts of spanning trees} has the greedy (Kruskal-by-type) vertices, and
phi_b(i) is the block-averaged row L(delta) on type i (it must be constant on each type).

For each network this script
  1. checks that every block-averaged row is type-only (exact rationals) and lists the single
     rows that are not;
  2. solves V as an LP over the vertices of Q (basic solution, support <= r);
  3. builds one tree per vertex used (Kruskal by type, lexicographic ties, which gives stars),
     expands it over the n shifts PHYSICALLY (flow by flow, exact), checks that every link's
     load equals the block prediction ("balanced"), and checks feasibility and value;
  4. computes OPT(LP_A) independently by column generation over ALL pairs (in- and
     out-arborescence, exact Edmonds pricing), rows = every link, no types or blocks;
  5. counts the distinct trees of the packing.
"""
import itertools, random, sys
from fractions import Fraction as F
from math import prod
import networkx as nx
from scipy.optimize import linprog
from find_regular_group import Topo
from odometer_experiment import ps_loads, extend_to_switches


# ----------------------------------------------------------------------------- networks
class Net:
    def __init__(self, t, coord, dims, name):
        self.t, self.coord, self.dims, self.name = t, coord, tuple(dims), name
        self.node = {c: v for v, c in coord.items()}
        self.n = prod(dims)
        assert len(coord) == self.n
        key = lambda c: sum(c[i] * prod(dims[:i]) for i in range(len(dims)))
        self.ranks = sorted(coord, key=lambda v: key(coord[v]))

    def add(self, c, d):
        return tuple((x + y) % m for x, y, m in zip(c, d, self.dims))

    def off(self, u, v):
        return tuple((y - x) % m for x, y, m in zip(self.coord[u], self.coord[v], self.dims))

    def shift(self, a):
        return {v: self.node[self.add(c, a)] for v, c in self.coord.items()}


def clos_servers(g, S, P, inside, C_nv, C_leaf, C_spine, spines=1):
    """Servers of g GPUs (clique or NVLink switch); every GPU of S servers linked to one leaf;
    P leaves, each linked to every spine.  Digits (GPU, server, leaf)."""
    t = Topo("")
    sp = [t.node(("spine", j), False) for j in range(spines)]
    coord = {}
    for l in range(P):
        leaf = t.node(("leaf", l), False)
        for x in sp:
            t.link(leaf, x, C_spine)
        for s in range(S):
            gp = [t.node(("gpu", i, s, l)) for i in range(g)]
            for i, v in enumerate(gp):
                coord[v] = (i, s, l)
                t.link(v, leaf, C_leaf)
            if inside == "clique":
                for i in range(g):
                    for j in range(i + 1, g):
                        t.link(gp[i], gp[j], C_nv)
            else:
                nv = t.node(("nvswitch", s, l), False)
                for v in gp:
                    t.link(v, nv, C_nv)
    name = (f"{P} leaves x {S} servers x {g} GPUs ({inside}), {spines} spine(s); "
            f"C_nv={C_nv}, C_leaf={C_leaf}, C_spine={C_spine}")
    return Net(t, coord, (g, S, P), name)


def rail(g, S, inside, C_nv, C_rail, C_spine, spines=1):
    """Rail-optimized: GPU i of every server linked to rail switch i; rails linked to spines.
    Digits (GPU, server)."""
    t = Topo("")
    rails = [t.node(("rail", i), False) for i in range(g)]
    sp = [t.node(("spine", j), False) for j in range(spines)]
    for r in rails:
        for x in sp:
            t.link(r, x, C_spine)
    coord = {}
    for s in range(S):
        gp = [t.node(("gpu", i, s)) for i in range(g)]
        for i, v in enumerate(gp):
            coord[v] = (i, s)
            t.link(v, rails[i], C_rail)
        if inside == "clique":
            for i in range(g):
                for j in range(i + 1, g):
                    t.link(gp[i], gp[j], C_nv)
        else:
            nv = t.node(("nvswitch", s), False)
            for v in gp:
                t.link(v, nv, C_nv)
    name = f"rail-optimized {S} servers x {g} GPUs ({inside}), {spines} spine(s); C_nv={C_nv}, C_rail={C_rail}, C_spine={C_spine}"
    return Net(t, coord, (g, S), name)


def fattree(k, C=1):
    """k-ary fat-tree.  Digits (host in edge, edge in pod, pod)."""
    h = k // 2
    t = Topo("")
    core = {(a, b): t.node(("core", a, b), False) for a in range(h) for b in range(h)}
    coord = {}
    for p in range(k):
        agg = [t.node(("agg", p, a), False) for a in range(h)]
        for a in range(h):
            for b in range(h):
                t.link(agg[a], core[(a, b)], C)
        for e in range(h):
            ed = t.node(("edge", p, e), False)
            for a in agg:
                t.link(ed, a, C)
            for x in range(h):
                v = t.node(("host", x, e, p))
                coord[v] = (x, e, p)
                t.link(v, ed, C)
    return Net(t, coord, (h, h, k), f"{k}-ary fat-tree")


def coset_clique(m, p, eps):
    """T51's network as a tiered network: p cliques of m ranks (capacity 1), all links between
    different cliques of capacity eps.  Digits (rank in clique, clique)."""
    t = Topo("")
    coord = {}
    for j in range(p):
        for i in range(m):
            coord[t.node(("r", i, j))] = (i, j)
    vs = list(coord)
    for a, u in enumerate(vs):
        for w in vs[a + 1:]:
            t.link(u, w, 1 if coord[u][1] == coord[w][1] else eps)
    return Net(t, coord, (m, p), f"{p} cliques of {m} ranks, cross links eps={eps}")


level = lambda d: max(i + 1 for i, x in enumerate(d) if x)           # highest nonzero digit
support = lambda d: tuple(i + 1 for i, x in enumerate(d) if x)       # which digits are nonzero


# ----------------------------------------------------------------------------- the study
def subgroup(net, gens):
    zero = tuple(0 for _ in net.dims)
    S, frontier = {zero}, [zero]
    while frontier:
        new = []
        for x in frontier:
            for d in gens:
                y = net.add(x, d)
                if y not in S:
                    S.add(y); new.append(y)
        frontier = new
    return S


def study(net, typ, out, cg=True):
    t, n, ranks = net.t, net.n, net.ranks
    pr = lambda *a: print(*a, file=out, flush=True)
    pr(f"=== {net.name}  (n={n})")
    for i in range(len(net.dims)):
        a = tuple(1 if j == i else 0 for j in range(len(net.dims)))
        assert extend_to_switches(t, net.shift(a)) is not None, "digit shift is not an automorphism"
    p = ps_loads(t)
    offs = sorted({net.off(u, v) for u in ranks for v in ranks if u != v})
    L = {}
    for (u, v), arcs in p.items():
        d = net.off(u, v)
        for e, f in arcs.items():
            L.setdefault(e, {}).setdefault(d, F(0))
            L[e][d] += f
    links = sorted(L)
    types = sorted({typ(d) for d in offs})
    D = {i: [d for d in offs if typ(d) == i] for i in types}
    assert all(typ(tuple((-x) % m for x, m in zip(d, net.dims))) == typ(d) for d in offs)
    r = len(types)

    # blocks: direct rank-rank links of one level and one capacity form one block; others singletons
    def chord(e):
        return t.rank[e[0]] and t.rank[e[1]]
    blocks = {}
    for e in links:
        key = ("direct", level(net.off(*e)), t.adj[e[0]][e[1]]) if chord(e) else e
        blocks.setdefault(key, []).append(e)
    not_type_only = [e for e in links if any(len({L[e].get(d, 0) for d in D[i]}) > 1 for i in types)]
    phi, bad_blocks = {}, []
    for b, es in blocks.items():
        avg = {d: sum((L[e].get(d, F(0)) for e in es), F(0)) / len(es) for d in offs}
        vals = {i: {avg[d] for d in D[i]} for i in types}
        if any(len(v) > 1 for v in vals.values()):
            bad_blocks.append(b)
        phi[b] = {i: max(vals[i]) for i in types}
    kinds = sorted({f"direct level {level(net.off(*e))}" if chord(e) else "-".join(str(t.label[x][0]) for x in e) for e in not_type_only})
    pr(f"  types ({r}): " + ", ".join(f"{i}:{len(D[i])} offsets" for i in types))
    pr(f"  rows: {len(links)} links, {len(blocks)} blocks; single rows not type-only: {len(not_type_only)} {kinds}; "
       f"blocks not type-only after averaging: {len(bad_blocks)}")

    # vertices of Q by greedy orders
    verts = {}
    for order in itertools.permutations(types):
        y, prev, gens = {}, 1, []
        for i in order:
            gens = gens + D[i]
            size = len(subgroup(net, gens))
            y[i] = n // prev - n // size
            prev = size
        verts.setdefault(tuple(y[i] for i in types), order)
    V = list(verts)
    cap = {b: t.adj[es[0][0]][es[0][1]] for b, es in blocks.items()}
    A_ub = [[float(2 * sum(v[k] * phi[b][i] for k, i in enumerate(types)) / n) for v in V] for b in blocks]
    res = linprog([-1.0] * len(V), A_ub=A_ub, b_ub=[float(cap[b]) for b in blocks], bounds=(0, None), method="highs-ds")
    assert res.status == 0
    theta = {v: x for v, x in zip(V, res.x) if x > 1e-12}
    val = sum(theta.values())
    pr(f"  Q has {len(V)} vertices; type LP value V = {val:.9f}; support {len(theta)} vertex(es): "
       + "; ".join(f"y={v} rate {x:.6f}" for v, x in theta.items()))

    # trees for the support, physical expansion over the n shifts
    shifts = [tuple(c) for c in itertools.product(*[range(m) for m in net.dims])]
    maps = [net.shift(a) for a in shifts]
    total, trees, balanced, unbal = {}, set(), True, {}
    for v, x in theta.items():
        order = verts[v]
        pos = {i: k for k, i in enumerate(order)}
        idx = {u: k for k, u in enumerate(ranks)}
        # Kruskal by type order.  Inside a type, pick the offset whose link {u,u+d} adds least to
        # the sum of squares of the symmetrized rows (L_e(d)+L_e(-d))/(n C_e), then the lowest
        # endpoints (a heuristic for balance; balance itself is checked exactly below).
        par = {u: u for u in ranks}
        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]; a = par[a]
            return a
        neg = lambda d: tuple((-x) % m for x, m in zip(d, net.dims))
        contrib = {d: {e: float(L[e].get(d, 0) + L[e].get(neg(d), 0)) / n / float(t.adj[e[0]][e[1]])
                       for e in links if L[e].get(d) or L[e].get(neg(d))} for d in offs}
        cur = {e: 0.0 for e in links}
        T = []
        for i in order:
            cand = [(idx[u], idx[w], u, w) for u in ranks for w in ranks
                    if idx[u] < idx[w] and typ(net.off(u, w)) == i]
            while True:
                live = [c for c in cand if find(c[2]) != find(c[3])]
                if not live:
                    break
                score = lambda d: sum(c * (2 * cur[e] + c) for e, c in contrib[d].items())
                _, _, u, w = min(live, key=lambda c: (round(score(net.off(c[2], c[3])), 12), c[0], c[1]))
                par[find(u)] = find(w); T.append((u, w))
                for e, c in contrib[net.off(u, w)].items():
                    cur[e] += c
        assert len(T) == n - 1
        assert tuple(sum(1 for u, w in T if typ(net.off(u, w)) == i) for i in types) == v
        load = {}
        for m in maps:
            trees.add(frozenset(frozenset((m[u], m[w])) for u, w in T))
            for u, w in T:
                for a, b in ((m[u], m[w]), (m[w], m[u])):
                    for e, f in p[(a, b)].items():
                        load[e] = load.get(e, 0) + f / n
        for b, es in blocks.items():
            pred = 2 * sum(v[k] * phi[b][i] for k, i in enumerate(types)) / n
            if any(load.get(e, 0) != pred for e in es):
                balanced = False
                unbal.setdefault(b, []).append(v)
        for e in links:
            total[e] = total.get(e, 0) + x * float(load.get(e, 0))
    worst = max(total[e] / float(t.adj[e[0]][e[1]]) for e in links)
    for b, vs in unbal.items():
        e = blocks[b][0]
        name = f"direct level {b[1]}" if b[0] == "direct" else "-".join(str(t.label[x][0]) for x in e)
        top = max(total[e] / float(t.adj[e[0]][e[1]]) for e in blocks[b])
        pr(f"    unbalanced block {name} ({len(blocks[b])} links) for y={vs}; its max load/capacity in the packing {top:.6f}")
    pr(f"  vertex trees balanced on every block (exact): {balanced}; packing max load/capacity = {worst:.9f}; "
       f"delivered value = {val / max(worst, 1):.9f}; distinct trees = {len(trees)} (r*n = {r * n})")

    rec = dict(name=net.name, n=n, r=r, val=val, support=len(theta), trees=len(trees), balanced=balanced,
               delivered=val / max(worst, 1), opt=None)
    if not cg:
        return rec
    # independent OPT(LP_A): column generation over all pairs, all links as rows
    Lf = {e: {d: float(c) for d, c in L[e].items()} for e in links}
    def column(flows):
        c = {}
        for a, b in flows:
            d = net.off(a, b)
            for e in links:
                x = Lf[e].get(d)
                if x:
                    c[e] = c.get(e, 0) + x / n
        return [c.get(e, 0) for e in links]
    star = [(ranks[0], w) for w in ranks[1:]]
    cols = [column(star + [(w, u) for u, w in star])]
    root = ranks[0]
    for it in range(5000):
        A = [[c[k] for c in cols] for k in range(len(links))]
        res = linprog([-1.0] * len(cols), A_ub=A, b_ub=[float(t.adj[e[0]][e[1]]) for e in links],
                      bounds=(0, None), method="highs-ds")
        y = [-m for m in res.ineqlin.marginals]
        W = {d: sum(y[k] * Lf[e].get(d, 0) for k, e in enumerate(links)) / n for d in offs}
        best, flows = 0.0, []
        for direction in ("in", "out"):
            G = nx.DiGraph()
            for a in ranks:
                for b in ranks:
                    if a != b and b != root:
                        G.add_edge(a, b, weight=W[net.off(b, a)] if direction == "in" else W[net.off(a, b)])
            arb = nx.minimum_spanning_arborescence(G)
            for a, b in arb.edges():
                flows.append((b, a) if direction == "in" else (a, b))
                best += G[a][b]["weight"]
        if best > 1 - 1e-9:
            break
        cols.append(column(flows))
    opt = -res.fun
    pr(f"  column generation over all pairs: OPT(LP_A) = {opt:.9f} after {it} rounds, {len(cols)} columns; "
       f"V - OPT = {val - opt:.2e}")
    rec["opt"] = opt
    return rec


if __name__ == "__main__":
    out = sys.stdout
    rng = random.Random(1)
    caps = [F(1, 4), F(1, 2), F(1), F(2), F(4), F(8)]
    recs = [study(fattree(4), level, out)]
    for inside in ("clique", "nvswitch"):
        for _ in range(6):
            recs.append(study(clos_servers(4, 2, 2, inside, rng.choice(caps), F(1), rng.choice(caps), spines=2), level, out))
    for inside in ("clique", "nvswitch"):
        for _ in range(6):
            recs.append(study(rail(4, 4, inside, rng.choice(caps), F(1), rng.choice(caps)), support, out))
    for _ in range(4):
        recs.append(study(rail(4, 3, "clique", rng.choice(caps), F(1), rng.choice(caps)), support, out))
    recs.append(study(clos_servers(8, 2, 2, "clique", F(1, 3), F(1), F(1, 2), spines=2), level, out))
    recs.append(study(clos_servers(8, 2, 2, "nvswitch", F(1, 3), F(1), F(1, 2), spines=2), level, out))
    recs.append(study(rail(8, 4, "nvswitch", F(1), F(1), F(1, 2)), support, out))
    ok = [x for x in recs if abs(x["val"] - x["opt"]) < 1e-7 and abs(x["delivered"] - x["val"]) < 1e-9]
    print(f"\nSUMMARY (switch-based networks): {len(ok)}/{len(recs)} cases with V = OPT(LP_A) by column generation "
          f"and the r-vertex shift packing delivering V; all balanced: {all(x['balanced'] for x in recs)}; "
          f"support sizes {sorted({x['support'] for x in recs})}; max distinct trees / n = "
          f"{max(x['trees'] / x['n'] for x in recs):.2f}", file=out)

    print("\nT51's network (tiered, two offset types):", file=out)
    for m, pp in ((4, 2), (3, 3), (6, 2)):
        eps = F(1, 2 * m * pp)
        x = study(coset_clique(m, pp, eps), level, out)
        print(f"  every pair puts its whole rate on one cross link (capacity eps), so any packing of value "
              f"c*OPT has >= c*OPT/eps = c*{x['opt'] / float(eps):.1f} pairs; n^2/(2p) = {(m * pp) ** 2 / (2 * pp):.1f}", file=out)
