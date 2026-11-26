#!/usr/bin/env python3
"""
Prototype: construct a group of automorphisms acting regularly on the ranks,
from the topology alone (no group supplied).

Method (see symmetric_dualcoll.tex, section "Finding the symmetry group from
the topology"): grow the group one generator at a time.  Each generator is found
by individualization-refinement (colour refinement on two copies of the graph),
with three extra rules that make the generators fit together:
  (C) the new symmetry commutes with everything built so far,
  (D) it moves every rank x to a rank that looks, from x, the way u looks from v0
      (same individualized colour = same pair class),
  (F) it moves every rank out of its current class, all cycles have equal length k,
      and its k-th power is an element already in the group.
Everything returned is verified independently (automorphism, closure, regularity).

Pure Python, no dependencies.  Computational evidence only, not proof.
"""
import sys, time, itertools, random
from collections import deque

sys.setrecursionlimit(100000)


# ----------------------------------------------------------------------------
# Topology
# ----------------------------------------------------------------------------
class Topo:
    def __init__(self, name):
        self.name = name
        self.adj = []          # adj[v] = {w: capacity}
        self.rank = []         # rank[v] = True for ranks, False for switches
        self.label = []

    def node(self, label, is_rank=True):
        self.adj.append({})
        self.rank.append(is_rank)
        self.label.append(label)
        return len(self.adj) - 1

    def link(self, u, v, cap=1):
        assert u != v
        self.adj[u][v] = cap
        self.adj[v][u] = cap

    @property
    def N(self):
        return len(self.adj)

    def ranks(self):
        return [v for v in range(self.N) if self.rank[v]]

    def arcs(self):
        return [(u, v) for u in range(self.N) for v in self.adj[u]]


def ring(n):
    t = Topo(f"ring n={n}")
    v = [t.node(i) for i in range(n)]
    for i in range(n):
        t.link(v[i], v[(i + 1) % n])
    return t


def torus(dims, caps=None):
    t = Topo("torus " + "x".join(map(str, dims)) + ("" if not caps else f" caps={caps}"))
    idx = {}
    for c in itertools.product(*[range(d) for d in dims]):
        idx[c] = t.node(c)
    for c in idx:
        for a, d in enumerate(dims):
            c2 = list(c); c2[a] = (c[a] + 1) % d
            t.link(idx[c], idx[tuple(c2)], caps[a] if caps else 1)
    return t


def hypercube(d):
    t = Topo(f"hypercube d={d}")
    for x in range(1 << d):
        t.node(x)
    for x in range(1 << d):
        for i in range(d):
            t.link(x, x ^ (1 << i))
    return t


def star(n):
    t = Topo(f"single switch n={n}")
    s = t.node("sw", False)
    for i in range(n):
        t.link(t.node(i), s)
    return t


def fattree(k, caps=(1, 1, 1)):
    t = Topo(f"fat-tree k={k}")
    h = k // 2
    core = {(a, c): t.node(("core", a, c), False) for a in range(h) for c in range(h)}
    for p in range(k):
        agg = [t.node(("agg", p, a), False) for a in range(h)]
        for a in range(h):
            for c in range(h):
                t.link(agg[a], core[(a, c)], caps[2])
        for e in range(h):
            es = t.node(("edge", p, e), False)
            for a in range(h):
                t.link(es, agg[a], caps[1])
            for x in range(h):
                t.link(t.node(("host", p, e, x)), es, caps[0])
    return t


def leafspine(L, S, hosts):
    t = Topo(f"leaf-spine L={L} S={S} hosts/leaf={hosts}")
    sp = [t.node(("spine", s), False) for s in range(S)]
    for l in range(L):
        lf = t.node(("leaf", l), False)
        for s in sp:
            t.link(lf, s, 2)
        for x in range(hosts):
            t.link(t.node(("host", l, x)), lf)
    return t


def hyperx(a, b, p):
    """Switches on an a x b grid, full mesh in every row and column, p hosts each."""
    t = Topo(f"HyperX {a}x{b}, {p} hosts/switch")
    sw = {(i, j): t.node(("sw", i, j), False) for i in range(a) for j in range(b)}
    for (i, j), s in sw.items():
        for i2 in range(i + 1, a):
            t.link(s, sw[(i2, j)], 2)
        for j2 in range(j + 1, b):
            t.link(s, sw[(i, j2)], 2)
        for x in range(p):
            t.link(t.node(("host", i, j, x)), s)
    return t


def dragonfly(a, h, p):
    """Canonical dragonfly, g = a*h+1 groups, 'consecutive' global arrangement."""
    g = a * h + 1
    t = Topo(f"dragonfly a={a} h={h} p={p} (g={g})")
    r = {(G, i): t.node(("rtr", G, i), False) for G in range(g) for i in range(a)}
    for G in range(g):
        for i in range(a):
            for i2 in range(i + 1, a):
                t.link(r[(G, i)], r[(G, i2)], 2)
            for x in range(p):
                t.link(t.node(("host", G, i, x)), r[(G, i)])
            for j in range(h):
                d = i * h + j + 1
                t.link(r[(G, i)], r[((G + d) % g, a - 1 - i)], 3)
    return t


def ccc(d):
    """Cube-connected cycles: a Cayley graph of a non-abelian (solvable) group."""
    t = Topo(f"cube-connected cycles d={d}")
    idx = {(x, i): t.node((x, i)) for x in range(1 << d) for i in range(d)}
    for (x, i), v in idx.items():
        t.link(v, idx[(x, (i + 1) % d)])
        t.link(v, idx[(x ^ (1 << i), i)], 2)
    return t


def petersen():
    t = Topo("Petersen graph (vertex-transitive, no regular group exists)")
    for i in range(10):
        t.node(i)
    for i in range(5):
        t.link(i, (i + 1) % 5)
        t.link(i, i + 5)
        t.link(i + 5, (i + 2) % 5 + 5)
    return t


# ----------------------------------------------------------------------------
# Colour refinement
# ----------------------------------------------------------------------------
def refine(adj, col):
    """Colour refinement (1-WL) to the stable colouring.  Capacities are link colours."""
    n = len(col)
    ncol = len(set(col))
    while True:
        ids = {}
        new = [0] * n
        for v in range(n):
            sig = (col[v], tuple(sorted((c, col[w]) for w, c in adj[v].items())))
            new[v] = ids.setdefault(sig, len(ids))
        col = new
        if len(ids) == ncol:
            return col
        ncol = len(ids)


def pair_classes(t):
    """cls[x][y] = canonical colour of y after individualizing x and refining.
    Equal values for (x,y) and (x',y') are necessary for a symmetry (x,y)->(x',y')."""
    intern = {}
    N = t.N
    base = refine(t.adj, [1 if t.rank[v] else 0 for v in range(N)])

    def run(x, rounds):
        col = [intern.setdefault(("init", base[v], v == x), len(intern)) for v in range(N)]
        hist = [len(set(col))]
        r = 0
        while rounds is None or r < rounds:
            col = [intern.setdefault((col[v], tuple(sorted((c, col[w]) for w, c in t.adj[v].items()))),
                                     len(intern)) for v in range(N)]
            r += 1
            hist.append(len(set(col)))
            if rounds is None and hist[-1] == hist[-2]:
                break
        return col, r

    ranks = t.ranks()
    rounds = max(run(x, None)[1] for x in ranks)   # same depth for everyone => comparable names
    cls = {x: run(x, rounds)[0] for x in ranks}
    return base, cls


# ----------------------------------------------------------------------------
# Group growing
# ----------------------------------------------------------------------------
class Budget(Exception):
    pass


def compose(a, b):
    """(a o b)(x) = a[b[x]]"""
    return [a[y] for y in b]


class Grower:
    """Grows a group of automorphisms that is free on the ranks, one generator at a time.

    modes, tried in this order at every step:
      central+D : new generator commutes with the group (C) and obeys the direction rule (D)
      central   : commutes with the group, no direction rule
      normal    : only normalizes the group (s a s^-1 = phi(a)); reaches non-abelian groups
    """
    MODES = ("central+D", "central", "normal")

    def __init__(self, t, prefer="continue", budget=4000, modes=None, max_alt=3, max_targets=12):
        self.t = t
        self.N = t.N
        self.prefer = prefer
        self.budget = budget
        self.modes = modes or self.MODES
        self.max_alt = max_alt
        self.max_targets = max_targets
        self.base, self.cls = pair_classes(t)
        N = self.N
        self.adj2 = [dict(a) for a in t.adj] + [{w + N: c for w, c in a.items()} for a in t.adj]
        self.ranks = t.ranks()
        self.v0 = self.ranks[0]
        self.dist0 = self.bfs(self.v0)
        self.elems = {self.v0: list(range(N))}   # image of v0 -> group element (permutation of all nodes)
        self.words = {self.v0: []}               # the same element as a word in the generators
        self.gens = []
        self.log = []
        self.stats = {"refinements": 0, "dead_ends": 0}
        self.extra_ok = None

    def bfs(self, s):
        d = [-1] * self.N
        d[s] = 0
        q = deque([s])
        while q:
            x = q.popleft()
            for y in self.t.adj[x]:
                if d[y] < 0:
                    d[y] = d[x] + 1
                    q.append(y)
        return d

    def orbit_ids(self):
        """Class id of every node under the current group."""
        oid = [-1] * self.N
        for x in range(self.N):
            if oid[x] < 0:
                for a in self.elems.values():
                    oid[a[x]] = x
        return oid

    # -- candidate conjugation maps phi ------------------------------------------
    def phis(self, u, mode):
        """Yield dicts key -> phi(element).  Identity first; in 'normal' mode also every map
        consistent with the pair classes: s(g v0) = phi(g) u must look from u like g v0 from v0."""
        ident = {k: a for k, a in self.elems.items()}
        yield ident
        if mode != "normal" or not self.gens:
            return
        at_u = {a[u]: a for a in self.elems.values()}            # element b with b(u) = y
        options = []
        for g in self.gens:
            want = self.cls[self.v0][g[self.v0]]
            options.append([b for y, b in sorted(at_u.items()) if self.cls[u][y] == want])
        count = 0
        for choice in itertools.product(*options):
            if all(c is g for c, g in zip(choice, self.gens)):
                continue
            phi = {}
            for k, w in self.words.items():
                p = list(range(self.N))
                for i in reversed(w):
                    p = compose(choice[i], p)
                phi[k] = p
            yield phi
            count += 1
            if count >= 24:
                return

    # -- one generator -----------------------------------------------------------
    def find_generators(self, u, mode):
        """Yield automorphisms s with s(v0) = u that extend the current group."""
        N, t = self.N, self.t
        oid = self.orbit_ids()
        c = self.cls[self.v0][u]
        direction = (mode == "central+D")
        order = sorted(range(N), key=lambda x: (not t.rank[x], self.dist0[x], x))
        keys = list(self.elems)

        def ok_rank(x, y):
            if oid[x] == oid[y]:
                return False                       # rule (F): must leave its class
            if direction and self.cls[x][y] != c:
                return False                       # rule (D): same relative position
            if self.extra_ok is not None and not self.extra_ok(x, y):
                return False                       # optional extra rule (used by recognize_tiered.py)
            return True

        for phi in self.phis(u, mode):
            pairs = [(self.elems[k], phi[k]) for k in keys]

            def propagate(assign, w, y):
                """Rule (C): s(a w) = phi(a) s(w) for every element a built so far."""
                new = dict(assign)
                used = set(new.values())
                for a, pa in pairs:
                    x2, y2 = a[w], pa[y]
                    if x2 in new:
                        if new[x2] != y2:
                            return None
                    else:
                        if y2 in used:
                            return None
                        new[x2] = y2
                        used.add(y2)
                return new

            def search(assign, last):
                if self.stats["refinements"] >= self.budget:
                    raise Budget()
                self.stats["refinements"] += 1
                col = [self.base[v] for v in range(N)] * 2
                for i, (x, y) in enumerate(assign.items()):
                    col[x] = col[N + y] = 10 ** 6 + i
                col = refine(self.adj2, col)
                c1, c2 = {}, {}
                for v in range(N):
                    c1.setdefault(col[v], []).append(v)
                    c2.setdefault(col[N + v], []).append(v)
                if c1.keys() != c2.keys() or any(len(c1[k]) != len(c2[k]) for k in c1):
                    return
                sig = {}
                for k, xs in c1.items():
                    if len(xs) == 1:
                        x, y = xs[0], c2[k][0]
                        if t.rank[x] and not ok_rank(x, y):
                            return
                        sig[x] = y
                if len(sig) == N:
                    s = [sig[x] for x in range(N)]
                    k = self.check_extension(s, oid)
                    if k:
                        yield s, k
                    return
                # what to individualize next: follow the chain, else nearest rank, else a switch
                w = None
                if last is not None and last not in sig:
                    w = last
                else:
                    for x in order:
                        if x not in sig:
                            w = x
                            break
                cands = c2[col[w]]
                if t.rank[w]:
                    cands = [y for y in cands if ok_rank(w, y)]
                dw = self.bfs(w)

                def key(y):
                    closing = y in assign or y in sig        # y already has an image: closes a cycle
                    if self.prefer == "close":
                        closing = not closing
                    return (oid[y] == oid[w], closing, dw[y], y)
                for y in sorted(cands, key=key):
                    new = propagate(assign, w, y)
                    if new is None:
                        continue
                    found = False
                    for r in search(new, y):
                        found = True
                        yield r
                    if not found:
                        self.stats["dead_ends"] += 1

            start = propagate({}, self.v0, u)
            if start is not None:
                yield from search(start, u)

    def check_extension(self, s, oid):
        """Extension lemma.  s is an automorphism; on the ranks s a s^-1 is again an element of
        the group for every generator a; all cycles of s on the current rank classes have the
        same length k; and s^k agrees on the ranks with an element of the group.  Returns k or 0."""
        N, t = self.N, self.t
        for x in range(N):
            if t.rank[x] != t.rank[s[x]]:
                return 0
            for w, cap in t.adj[x].items():
                if t.adj[s[x]].get(s[w]) != cap:
                    return 0
        for g in self.gens:                         # s g = b s on the ranks, b in the group
            img = s[g[self.v0]]                     # = b(s(v0)) = b(u)
            b = None
            for cand in self.elems.values():
                if cand[s[self.v0]] == img:
                    b = cand
                    break
            if b is None or any(s[g[r]] != b[s[r]] for r in self.ranks):
                return 0
        k, x = 1, s[self.v0]
        while oid[x] != oid[self.v0]:
            x = s[x]
            k += 1
        a = self.elems[x]
        for r in self.ranks:
            y = r
            for j in range(1, k + 1):
                y = s[y]
                if j < k and oid[y] == oid[r]:
                    return 0
            if y != a[r]:
                return 0
        return k

    def extend(self, s, k):
        new, words = {}, {}
        power = list(range(self.N))
        gi = len(self.gens)
        for j in range(k):
            for key, a in self.elems.items():
                b = compose(power, a)
                new[b[self.v0]] = b
                words[b[self.v0]] = [gi] * j + self.words[key]
            power = compose(s, power)
        assert len(new) == k * len(self.elems)
        self.elems, self.words = new, words
        self.gens.append(s)

    def targets(self):
        """One target rank per pair class seen from v0, nearest first."""
        seen, out = set(), []
        for r in sorted(self.ranks, key=lambda r: (self.dist0[r], r)):
            if r in self.elems:
                continue
            c = self.cls[self.v0][r]
            if c not in seen:
                seen.add(c)
                out.append(r)
        return out[:self.max_targets]

    def grow(self):
        """Depth-first over generator choices; keeps the largest group found."""
        best = [None]

        def snapshot():
            return (dict(self.elems), dict(self.words), list(self.gens), list(self.log))

        def restore(st):
            self.elems, self.words, self.gens, self.log = dict(st[0]), dict(st[1]), list(st[2]), list(st[3])

        def dfs():
            if best[0] is None or len(self.elems) > len(best[0][0]):
                best[0] = snapshot()
            if len(self.elems) == len(self.ranks):
                return True
            here = snapshot()
            for mode in self.modes:
                for u in self.targets():
                    for s, k in itertools.islice(self.find_generators(u, mode), self.max_alt):
                        self.extend(s, k)
                        self.log.append((self.t.label[u], k, mode))
                        if dfs():
                            return True
                        restore(here)
            return False

        try:
            dfs()
        except Budget:
            pass
        restore(best[0])
        return self.log

    # -- independent verification ------------------------------------------------
    def verify(self):
        """Independent check of the result.  (1) Every element is an automorphism.  (2) The table
        is closed under composition with every generator, on the ranks, so it is the group the
        generators induce on the ranks.  (3) For every rank r the |A| images a(r) are distinct,
        so no element other than the identity fixes a rank (the action on the ranks is free)."""
        t, N = self.t, self.N
        ranks = self.ranks
        for a in self.elems.values():
            if sorted(a) != list(range(N)):
                return False
            for x in range(N):
                if t.rank[x] != t.rank[a[x]]:
                    return False
                for w, cap in t.adj[x].items():
                    if t.adj[a[x]].get(a[w]) != cap:
                        return False
        for g in self.gens:
            for img, b in self.elems.items():
                cc = self.elems.get(g[img])
                if cc is None or any(g[b[r]] != cc[r] for r in ranks):
                    return False
        for r in ranks:
            if len({a[r] for a in self.elems.values()}) != len(self.elems):
                return False
        return True

    def is_abelian(self):
        return all(a[b[r]] == b[a[r]] for a in self.gens for b in self.gens for r in self.ranks)

    def link_classes(self):
        parent = {}

        def find(x):
            while parent.setdefault(x, x) != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for (x, y) in self.t.arcs():
            for g in self.gens:
                ra, rb = find((x, y)), find((g[x], g[y]))
                if ra != rb:
                    parent[ra] = rb
        return len({find(e) for e in self.t.arcs()})

    def cr_link_classes(self):
        return len({(self.base[x], self.base[y], c) for x in range(self.N) for y, c in self.t.adj[x].items()})


def run(t, **kw):
    t0 = time.time()
    g = Grower(t, **kw)
    log = g.grow()
    el = time.time() - t0
    n = len(g.ranks)
    size = len(g.elems)
    ok = g.verify()
    rank_colours = len({g.base[r] for r in g.ranks})
    return dict(name=t.name, n=n, N=t.N, size=size, regular=(size == n and ok), verified=ok,
                cyc=[k for _, k, _ in log], modes=[m for _, _, m in log], abelian=g.is_abelian(), mA=g.link_classes(), mCR=g.cr_link_classes(),
                rank_colours=rank_colours, refinements=g.stats["refinements"],
                dead_ends=g.stats["dead_ends"], secs=el, grower=g)


ZOO = [
    lambda: ring(12), lambda: ring(15), lambda: torus((4, 4)), lambda: torus((5, 5)),
    lambda: torus((4, 6)), lambda: torus((6, 6), caps=(1, 2)), lambda: torus((4, 4, 4)),
    lambda: hypercube(3), lambda: hypercube(4), lambda: hypercube(6),
    lambda: star(8), lambda: star(30),
    lambda: leafspine(4, 2, 3), lambda: leafspine(6, 3, 8),
    lambda: fattree(4), lambda: fattree(6), lambda: fattree(8),
    lambda: hyperx(3, 4, 2), lambda: hyperx(4, 4, 4),
    lambda: dragonfly(2, 1, 1), lambda: dragonfly(4, 2, 2),
    lambda: ccc(3), lambda: ccc(4), lambda: petersen(),
]

if __name__ == "__main__":
    prefer = sys.argv[1] if len(sys.argv) > 1 else "continue"
    print(f"choice preference: {prefer}")
    print(f"{'topology':40s} {'n':>4s} {'N':>4s} {'|A|':>4s} {'regular':>7s} {'abel':>5s} {'cyclic factors':>14s} "
          f"{'m_A':>4s} {'m_CR':>4s} {'refine':>6s} {'dead':>5s} {'sec':>6s}")
    for mk in ZOO:
        r = run(mk(), prefer=prefer)
        print(f"{r['name'][:40]:40s} {r['n']:4d} {r['N']:4d} {r['size']:4d} {str(r['regular']):>7s} {str(r['abelian']):>5s} "
              f"{'x'.join(map(str, r['cyc'])) or '-':>14s} {r['mA']:4d} {r['mCR']:4d} {r['refinements']:6d} "
              f"{r['dead_ends']:5d} {r['secs']:6.1f}")
