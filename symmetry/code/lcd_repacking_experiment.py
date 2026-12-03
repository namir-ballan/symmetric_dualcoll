#!/usr/bin/env python3
"""LCD repacking (Theorem T54, Proposition T55 and the Examples remark of symmetric_dualcoll.tex):
evidence, not proof.

1. For many topologies, groups H and representative trees T: D_T (least common denominator of
   nu_c(T)/|c|), the class size |H.T|, a packing of D_T edge-disjoint spanning trees of the
   multigraph D_T*y^T (matroid partition), checked to cover y^T exactly; lower bounds and, for small
   cases, the exact least number of distinct trees with any rates (MILP over all spanning trees).
   SR with unique routes and PS with symmetric pairs (T,T) are the same at this logical level.
2. The proposed search over l: which l pass, and what a plain binary search returns.
3. Copies (D_T) versus distinct trees: plain packing vs peeling; the explicit K_5 cover; chains of
   switch bundles.
LB(any rates) = max(ceil(L_x/(n-1)) (T25(a)), ceil(1/omega_T)) (bottleneck bound, T55(d)).
Usage: python3 lcd_repacking_experiment.py [sections, e.g. 23] [--from=N]
   (section 1 takes about 40 minutes, mostly MILP time limits; cases with D_T > MAX_PACK = 300, the
   two (4,2,4) wreath-product random trees with D_T = 384, get D_T and the lower bound but no packing;
   --from=N resumes section 1 at case N; sections 2 and 3 take about a minute)"""
import itertools, math, random, sys, time
from fractions import Fraction as F
from collections import defaultdict, deque
from lcd_core import *

def perm_from(fn, n): return tuple(fn(i) for i in range(n))

def orbit_size_tree(T, gens, act=act_edge, cap=300000):
    T = frozenset(T); seen = {T}; q = deque([T])
    while q:
        X = q.popleft()
        for g in gens:
            Y = frozenset(act(g, e) for e in X)
            if Y not in seen:
                seen.add(Y); q.append(Y)
                if len(seen) > cap: return None
    return len(seen)

def norm(e): return (e[0], e[1]) if e[0] < e[1] else (e[1], e[0])

def random_spanning_tree(n, links, rng):
    """uniform-ish random spanning tree of the graph (random weights + Kruskal)"""
    ls = list(links); rng.shuffle(ls); uf = UF(); out = []
    for e in ls:
        if uf.find(e[0]) != uf.find(e[1]): uf.union(e[0], e[1]); out.append(norm(e))
    assert len(out) == n - 1
    return out

FROM = 1    # section 1 resumes at this case number (--from=N); earlier cases are skipped but the
CASE = 0    # random trees are still drawn, so case N is the same as in a full run
MAX_PACK = 300   # the pure-Python packing is about cubic in D; larger D only gets D_T and bounds

def run_case(name, n, gens, T, all_pairs=True, links=None, true_min=False, cap=300000):
    global CASE
    CASE += 1
    if CASE < FROM: return None, None
    objs = [(u, v) for u in range(n) for v in range(u + 1, n)] if all_pairs else sorted({norm(e) for e in links})
    cid, sizes = orbits(objs, gens, act_edge)
    T = [norm(e) for e in T]
    y, nu = class_load(T, cid, sizes)
    D = lcd(y)
    cls = orbit_size_tree(T, gens, cap=cap)
    Lx = sum(1 for v in y.values() if v > 0)
    lb_count, lb_bott = lower_bounds(n, y)
    t0 = time.time()
    if D > MAX_PACK:
        print(f'{name:44s} n={n:3d} |class|={str(cls) if cls else ">"+str(cap):>8s} L_x={Lx:4d} '
              f'D={D:5d} packed=skipped (D > {MAX_PACK}: too slow here) '
              f'LB(any rates)={max(lb_count, lb_bott)}', flush=True)
        return D, None
    trees = pack_spanning_trees(n, {e: int(v * D) for e, v in y.items()}, D)
    ok = trees is not None and verify_cover(trees, y, D)
    distinct = len({frozenset(t) for t in trees}) if trees else None
    tm = ''
    if true_min:
        r, ntrees, opt = min_trees_any_rates(n, y)
        tm = f'{r}{"" if opt else "?"}'
    print(f'{name:44s} n={n:3d} |class|={str(cls) if cls else ">"+str(cap):>8s} L_x={Lx:4d} '
          f'D={D:5d} packed={"yes" if ok else "NO"} distinct={distinct} '
          f'LB(any rates)={max(lb_count, lb_bott)} min(any rates)={tm or "-"}  ({time.time()-t0:.1f}s)', flush=True)
    return D, ok

def section1():
    rng = random.Random(2026)
    print('=== 1. LCD repacking of one class: D = lcm of reduced denominators of nu_c/|c|; '
          'D spanning trees found by matroid partition and checked to cover the class load exactly')
    # single switch
    for n in range(4, 10):
        cyc = perm_from(lambda i: (i + 1) % n, n); swp = perm_from(lambda i: {0: 1, 1: 0}.get(i, i), n)
        ref = perm_from(lambda i: (-i) % n, n)
        path = [(i, i + 1) for i in range(n - 1)]; star = [(0, i) for i in range(1, n)]
        for gname, gens in (('S_n', [cyc, swp]), ('D_n', [cyc, ref]), ('Z_n', [cyc])):
            for tname, T in (('Ham. path', path), ('star', star)):
                run_case(f'single switch, H={gname}, {tname}', n, gens, T, true_min=(n <= 7))
        if n % 2 == 0:
            h = n // 2   # T21's double star on the path's ends 0 and n-1
            ds = [(0, n - 1)] + [(0, i) for i in range(1, h)] + [(n - 1, i) for i in range(h, n - 1)]
            run_case(f'single switch, H=Z_n, T21 double star', n, [cyc], ds, true_min=(n <= 7))
    # ring
    for n in (5, 6, 8, 9):
        cyc = perm_from(lambda i: (i + 1) % n, n); ref = perm_from(lambda i: (-i) % n, n)
        links = [(i, (i + 1) % n) for i in range(n)]
        run_case('ring, H=D_n, path', n, [cyc, ref], [(i, i + 1) for i in range(n - 1)], all_pairs=False,
                 links=links, true_min=True)
    # torus
    for k in (3, 4, 5, 6):
        n = k * k; idx = lambda x, y: (x % k) + k * (y % k)
        tx = perm_from(lambda i: idx(i % k + 1, i // k), n); ty = perm_from(lambda i: idx(i % k, i // k + 1), n)
        sw = perm_from(lambda i: idx(i // k, i % k), n); rf = perm_from(lambda i: idx(-(i % k), i // k), n)
        links = [(idx(x, y), idx(x + 1, y)) for x in range(k) for y in range(k)] + \
                [(idx(x, y), idx(x, y + 1)) for x in range(k) for y in range(k)]
        comb = [(idx(x, y), idx(x + 1, y)) for y in range(k) for x in range(k - 1)] + \
               [(idx(0, y), idx(0, y + 1)) for y in range(k - 1)]
        snake = []
        order = [idx(x if y % 2 == 0 else k - 1 - x, y) for y in range(k) for x in range(k)]
        snake = [(order[i], order[i + 1]) for i in range(n - 1)]
        for gname, gens in (('translations', [tx, ty]), ('full', [tx, ty, sw, rf])):
            run_case(f'torus {k}x{k}, H={gname}, comb', n, gens, comb, all_pairs=False, links=links,
                     true_min=(k == 3))
            run_case(f'torus {k}x{k}, H={gname}, snake', n, gens, snake, all_pairs=False, links=links,
                     true_min=(k == 3))
            for r in range(2):
                run_case(f'torus {k}x{k}, H={gname}, random tree {r}', n, gens,
                         random_spanning_tree(n, links, rng), all_pairs=False, links=links, true_min=(k == 3))
    # hypercube
    for d in (3, 4, 5):
        n = 2 ** d
        trans = [perm_from(lambda x, b=b: x ^ (1 << b), n) for b in range(d)]
        def bitperm(p):
            return perm_from(lambda x: sum(((x >> i) & 1) << p[i] for i in range(d)), n)
        full = trans + [bitperm([1, 0] + list(range(2, d))), bitperm(list(range(1, d)) + [0])]
        links = [(x, x ^ (1 << b)) for x in range(n) for b in range(d) if x < x ^ (1 << b)]
        binom = [(x, x & (x - 1)) for x in range(1, n)]
        gray = [i ^ (i >> 1) for i in range(n)]; gpath = [(gray[i], gray[i + 1]) for i in range(n - 1)]
        for gname, gens in (('translations', trans), ('full', full)):
            run_case(f'hypercube d={d}, H={gname}, binomial tree', n, gens, binom, all_pairs=False, links=links,
                     true_min=(d == 3))
            run_case(f'hypercube d={d}, H={gname}, Gray path', n, gens, gpath, all_pairs=False, links=links,
                     true_min=(d == 3))
    # tiered: fat-tree k=4 / leaf-spine, PS symmetric pairs, ranks = digit vectors (host, edge, pod)
    def tiered(ks):
        n = math.prod(ks)
        digs = list(itertools.product(*[range(k) for k in reversed(ks)]))
        digs = [tuple(reversed(t)) for t in digs]; ix = {t: i for i, t in enumerate(digs)}
        return n, digs, ix
    for ks, nm in (((2, 2, 4), 'fat-tree k=4 (hosts)'), ((4, 4), 'leaf-spine 4 leaves x 4'),
                   ((2, 3), 'tiered (2,3)'), ((3, 2), 'tiered (3,2)'), ((2, 2, 2), 'tiered (2,2,2)'),
                   ((4, 2, 4), 'tiered (4,2,4)')):
        n, digs, ix = tiered(ks); L = len(ks)
        shifts = []
        for j in range(L):
            shifts.append(perm_from(lambda i, j=j: ix[tuple((d + (1 if t == j else 0)) % ks[t] for t, d in enumerate(digs[i]))], n))
        # full wreath product: swap two copies inside one unit at every level
        wreath = list(shifts)
        for j in range(L):
            # transposition of digit j values 0<->1 inside the unit whose higher digits are all 0
            def tr(i, j=j):
                d = list(digs[i])
                if all(d[t] == 0 for t in range(j + 1, L)) and d[j] in (0, 1):
                    d[j] = 1 - d[j]
                return ix[tuple(d)]
            wreath.append(perm_from(tr, n))
        # hierarchical tree: star at digit-0 inside every level-1 unit, then join unit leaders
        hier = []
        for i, d in enumerate(digs):
            # parent: first nonzero digit (lowest level) set to 0
            for j in range(L):
                if d[j] != 0:
                    p = list(d); p[j] = 0; hier.append((i, ix[tuple(p)])); break
        # chain variant: within each unit, a path over the copies
        chain = []
        for i, d in enumerate(digs):
            for j in range(L):
                if d[j] != 0:
                    p = list(d); p[j] -= 1
                    for t in range(j): p[t] = 0
                    if all(d[t] == 0 for t in range(j)): chain.append((i, ix[tuple(p)]))
                    break
        assert len(hier) == n - 1 and len(chain) == n - 1, (len(hier), len(chain))
        for gname, gens in (('regular A (digit shifts)', shifts), ('full wreath product', wreath)):
            run_case(f'{nm}, H={gname}, hier. star tree', n, gens, hier, true_min=(n <= 7))
            run_case(f'{nm}, H={gname}, hier. path tree', n, gens, chain, true_min=(n <= 7))
            for r in range(2):
                run_case(f'{nm}, H={gname}, random tree {r}', n, gens,
                         random_spanning_tree(n, [(u, v) for u in range(n) for v in range(u + 1, n)], rng),
                         true_min=(n <= 7))
    # T51: complete graph on Z_n, cosets of pZ_n
    for n in (6, 8, 9, 12):
        p = min(q for q in range(2, n + 1) if n % q == 0)
        cyc = perm_from(lambda i: (i + 1) % n, n)
        # coset-preserving: swap two members of coset 0 (0 and p), and the rotations permute cosets
        sw = perm_from(lambda i: {0: p, p: 0}.get(i, i), n)
        hier = [(i, i % p) for i in range(p, n)] + [(r, r + 1) for r in range(p - 1)]
        for gname, gens in (('rotations', [cyc]), ("H' coset-preserving", [cyc, sw])):
            run_case(f'T51 network p={p}, H={gname}, hier. tree', n, gens, hier, true_min=(n <= 7))


def section2():
    print('=== 2. Search over l: feasible l = multiples of D (check (ii) never fails when (i) holds)')
    cases = []
    n = 8; pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    cases.append(('single switch n=8, H=S_8 (any tree)', n, {e: F(2, 8) for e in pairs}))
    n = 6; cyc = tuple((i + 1) % n for i in range(n))
    cid, sizes = orbits([(u, v) for u in range(n) for v in range(u + 1, n)], [cyc], act_edge)
    y, _ = class_load([(0, i) for i in range(1, n)], cid, sizes)
    cases.append(('single switch n=6, H=Z_6, star', n, y))
    y, _ = class_load([(0, 5), (0, 1), (0, 2), (3, 5), (4, 5)], cid, sizes)
    cases.append(('single switch n=6, H=Z_6, T21 double star', n, y))
    for name, n, y in cases:
        D = lcd(y); row = []
        for l in range(1, 3 * D + 1):
            integral = all((v * l).denominator == 1 for v in y.values())
            packs = None
            if integral:
                packs = pack_spanning_trees(n, {e: int(v * l) for e, v in y.items()}, l) is not None
            row.append(f'{l}:{"pass" if integral and packs else ("FAILS(ii)" if integral else "-")}')
        lo, hi, tested = 1, 3 * D, []
        def feas(l):
            return all((v * l).denominator == 1 for v in y.values()) and \
                pack_spanning_trees(n, {e: int(v * l) for e, v in y.items()}, l) is not None
        while lo < hi:
            mid = (lo + hi) // 2; tested.append(mid)
            if feas(mid): hi = mid
            else: lo = mid + 1
        print(f'  {name}: D={D}; l=1..{3*D}: ' + ' '.join(row))
        print(f'     plain binary search on [1,{3*D}] tests {tested} and returns {lo} (least feasible: {D})')

def section3(rng):
    print('=== 3. Copies (D) versus distinct trees: plain packing vs peeling')
    def report(name, n, y, reps=3):
        D = lcd(y); mult = {e: int(v * D) for e, v in y.items()}
        tr = pack_spanning_trees(n, mult, D)
        plain = len({frozenset(t) for t in tr})
        best = None
        for _ in range(reps):
            pe = lcd_peel(n, mult, D, rng)
            cnt = {}
            for T, t in pe:
                for e in T: cnt[e] = cnt.get(e, 0) + t
            assert cnt == {e: m for e, m in mult.items() if m > 0}
            if best is None or len(pe) < len(best): best = pe
        print(f'  {name:40s} D={D:4d} distinct trees: plain packing {plain:3d}, peeling {len(best):3d} '
              f'(multiplicities {sorted(t for _, t in best)})', flush=True)
        return best
    for n in (5, 7, 9):
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
        report(f'single switch n={n}, H=S_{n}', n, {e: F(2, n) for e in pairs})
    k = 3; n = 9; idx = lambda x, y: (x % k) + k * (y % k)
    def norm(e): return (min(e), max(e))
    tx = tuple(idx(i % k + 1, i // k) for i in range(n)); ty = tuple(idx(i % k, i // k + 1) for i in range(n))
    links = sorted({norm((idx(x, y), idx(x + 1, y))) for x in range(k) for y in range(k)} |
                   {norm((idx(x, y), idx(x, y + 1))) for x in range(k) for y in range(k)})
    cid, sizes = orbits(links, [tx, ty], act_edge)
    comb = [norm((idx(x, y), idx(x + 1, y))) for y in range(k) for x in range(k - 1)] + \
           [norm((idx(0, y), idx(0, y + 1))) for y in range(k - 1)]
    y, _ = class_load(comb, cid, sizes)
    report('torus 3x3, translations, comb', n, y)
    for primes in ((2, 3), (2, 3, 5), (2, 3, 5, 7)):
        n = len(primes) + 1; y = {}
        for i, p in enumerate(primes):
            for j in range(p): y[(i, i + 1, j)] = F(1, p)    # routed link of bundle i through switch j
        report(f'chain of bundles p={primes}', n, y)
    print('  explicit cover for n=5, H=S_5 (rates 2/5,1/5,1/5,1/5):')
    T = [[(0, 1), (0, 3), (1, 4), (2, 4)], [(0, 2), (0, 4), (1, 2), (2, 3)], [(0, 2), (1, 2), (1, 3), (3, 4)],
         [(0, 4), (1, 3), (2, 3), (3, 4)]]
    w = [F(2, 5), F(1, 5), F(1, 5), F(1, 5)]
    ok = all(sum(wt for t, wt in zip(T, w) if e in t) == F(2, 5) for e in [(u, v) for u in range(5) for v in range(u + 1, 5)])
    trees_ok = all(len(t) == 4 and pack_spanning_trees(5, {e: 1 for e in t}, 1) is not None for t in T)
    print(f'     all four are spanning trees: {trees_ok}; every pair gets exactly 2/5: {ok}')


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--from=')]
    for a in sys.argv[1:]:
        if a.startswith('--from='): FROM = int(a.split('=')[1])
    which = args[0] if args else '123'
    if '1' in which: section1()
    if '2' in which: section2()
    if '3' in which: section3(random.Random(11))
