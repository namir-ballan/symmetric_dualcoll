#!/usr/bin/env python3
"""Evidence for Proposition T58 (D_P is not enough under regular symmetry) and the narrowed P10
(is D_P enough for a commutative group acting regularly on the ranks?).  PS model.  Computational
checks are evidence, not proof.  Needs lcd_core.py, lcd_ps.py, lcd_pair_idp_exhaustive.py, lcd_ps_p10.py.

Regular H: ranks = elements of H, H acting by left multiplication, class of (u, v) = u^-1 v, classes
C_g = {(u, ug)}.  A class load is given by t = (t_g): the load t_g on every arc of C_g, where 2t is the
vector of class counts of a pair (then D_P = n/2 and the question is whether the load splits into n/2 pairs).

  1. T58: A_4 (12 ranks) and S_4 (24 ranks) with a = involution, b = element of order 3.
  2. Sampled class loads under the regular groups of order 10 and 12 (random, and concentrated on 2-3
     classes), exact split test (lcd_ps.decomposable: MILP over all cut conditions).
  3. Order 8: for every class load, the n/2 translates kQ (k in an index-2 subgroup K) of one pair Q.
  4. Transitive groups on 6, 7, 8 ranks that are not regular and have a class not closed under reversal.
usage: python3 lcd_ps_p10b.py [1] [2] [3] [4]   (default: all)"""
import itertools, random, sys, time
from fractions import Fraction as Fr
from collections import defaultdict
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from lcd_core import orbits, act_arc, group_closure, lcd
import lcd_ps
from lcd_ps import random_arborescence
from lcd_ps_p10 import regular_groups, labeled_trees

def split(n, z, l, integer=True, time_limit=600):
    """exact split test of lcd_ps (Edmonds with prescribed roots, all cut conditions), with the solver status:
    'yes' / 'no' / 'undecided' (time limit)"""
    captured = {}
    real = lcd_ps.milp
    def spy(*a, **k):
        k['options'] = {'time_limit': time_limit}; r = real(*a, **k); captured['s'] = r.status; return r
    lcd_ps.milp = spy
    try: lcd_ps.split_system(n, z, l, integer)
    finally: lcd_ps.milp = real
    return {0: 'yes', 2: 'no'}.get(captured['s'], 'undecided')

# ------------------------------------------------------------------ groups
def table(elems, mul):
    idx = {e: i for i, e in enumerate(elems)}
    return [[idx[mul(x, y)] for y in elems] for x in elems]

def perm_group(gens):
    """all products of the generators (permutations as tuples, x*y = apply y first), identity first"""
    n = len(gens[0]); e = tuple(range(n)); G = {e}; fr = [e]
    mul = lambda x, y: tuple(x[y[i]] for i in range(n))
    while fr:
        x = fr.pop()
        for g in gens:
            y = mul(x, g)
            if y not in G: G.add(y); fr.append(y)
    G = sorted(G, key=lambda p: (p != e, p))
    return G, mul

def order12_10():
    dih = lambda k: table([(i, j) for j in range(2) for i in range(k)],
                          lambda x, y: ((x[0] + (y[0] if x[1] == 0 else -y[0])) % k, (x[1] + y[1]) % 2))
    def ab(*mods):
        el = list(itertools.product(*[range(m) for m in mods]))
        return table(el, lambda x, y: tuple((p + q) % m for p, q, m in zip(x, y, mods)))
    dic3 = table([(i, j) for j in range(4) for i in range(3)],
                 lambda x, y: ((x[0] + (y[0] if x[1] % 2 == 0 else -y[0])) % 3, (x[1] + y[1]) % 4))
    A4, mul = perm_group([(1, 0, 3, 2), (1, 2, 0, 3)])
    return [('Z_10', ab(10)), ('D_5', dih(5)), ('Z_12', ab(12)), ('Z_2 x Z_6', ab(2, 6)), ('D_6', dih(6)),
            ('Dic_3', dic3), ('A_4', table(A4, mul))]

# ------------------------------------------------------------------ 1. T58
def t58_arborescences(n, A, B, Binv):
    """in-/out-arborescences using classes a, b with exactly one class-b arc per non-root rung {u, ua}"""
    rungs = sorted({tuple(sorted((u, A[u]))) for u in range(n)})
    ins, outs = [], []
    for r in range(n):
        rr = tuple(sorted((r, A[r]))); others = [p for p in rungs if p != rr]
        for ch in itertools.product((0, 1), repeat=len(others)):
            pin = {A[r]: r}; pout = {A[r]: r}
            for p, c in zip(others, ch):
                x, y = p[c], p[1 - c]
                pin[x] = B[x]; pin[y] = x          # exit x leaves by class b, its partner points to x
                pout[x] = Binv[x]; pout[y] = x     # entry x is entered by class b, x points to its partner
            for par, lst, inward in ((pin, ins, True), (pout, outs, False)):
                ok = True
                for v in range(n):
                    seen = set(); w = v
                    while w != r:
                        if w in seen: ok = False; break
                        seen.add(w); w = par[w]
                    if not ok: break
                if ok: lst.append((r, [((v, w) if inward else (w, v)) for v, w in par.items()]))
    return ins, outs

def exact_cover(n, arcs, ins, outs, load, l, time_limit=600):
    ai = {a: i for i, a in enumerate(arcs)}
    cols = []
    for r, al in ins + outs:
        c = np.zeros(len(arcs))
        for a in al: c[ai[a]] += 1
        cols.append(c)
    P = np.array(cols).T
    Rin = np.zeros((n, len(ins))); Rout = np.zeros((n, len(outs)))
    for i, (r, _) in enumerate(ins): Rin[r, i] = 1
    for j, (r, _) in enumerate(outs): Rout[r, j] = 1
    M = np.vstack([P, np.hstack([Rin, -Rout]), np.concatenate([np.ones(len(ins)), np.zeros(len(outs))])[None, :]])
    rhs = np.concatenate([load, np.zeros(n), [l]]); N = M.shape[1]
    res = milp(np.zeros(N), constraints=LinearConstraint(M, rhs, rhs), integrality=np.ones(N),
               bounds=Bounds(np.zeros(N), np.full(N, np.inf)), options={'time_limit': time_limit})
    return {0: 'cover exists', 2: 'NO cover'}.get(res.status, 'undecided (' + res.message[:30] + ')')

def section1(with_s4=True):
    print('=== 1. T58: H regular, generated by an involution a and an element b of odd order, 4 | n')
    cases = [('A_4', [(1, 0, 3, 2), (1, 2, 0, 3)], [6, 12, 18])]
    if with_s4: cases.append(('S_4', [(1, 0, 2, 3), (0, 2, 3, 1)], [12, 24]))
    for name, (a, b), ls in cases:
        G, mul = perm_group([a, b]); n = len(G); idx = {g: i for i, g in enumerate(G)}
        ia, ib = idx[a], idx[b]; T = table(G, mul)
        A = [T[u][ia] for u in range(n)]; B = [T[u][ib] for u in range(n)]; Binv = [B.index(v) for v in range(n)]
        k = 1; x = ib
        while x != 0: x = T[x][ib]; k += 1
        assert T[ia][ia] == 0 and k % 2 == 1 and n % 4 == 0
        t0 = time.time(); ins, outs = t58_arborescences(n, A, B, Binv)
        R0 = next(al for r, al in ins if r == 0); D0 = next(al for r, al in outs if r == 0)
        cls = lambda u, v: T[next(i for i in range(n) if T[i][u] == 0)][v]
        s = defaultdict(int)
        for u, v in R0 + D0: s[cls(u, v)] += 1
        y = {g: Fr(c, n) for g, c in s.items()}
        print(f'  {name}: n={n}, ord(b)={k}; pair at rank 1 with class counts s_a={s[ia]}, s_b={s[ib]}: '
              f'D_P={lcd(y)}, D^pm={lcd({**{(0, g): Fr(c // 2, n) for g, c in s.items()}})}; '
              f'{len(ins)} in- and {len(outs)} out-arborescences with one class-b arc per non-root rung '
              f'({time.time()-t0:.0f}s)', flush=True)
        arcs = [(u, A[u]) for u in range(n)] + [(u, B[u]) for u in range(n)]
        for l in ls:
            load = np.array([l] * n + [l * (n - 2) // n] * n, dtype=float); t0 = time.time()
            print(f'     l = {l:2d}: exact cover by such arborescences: {exact_cover(n, arcs, ins, outs, load, l)}'
                  f'  ({time.time()-t0:.0f}s)', flush=True)
        if n <= 12:   # independent check with the general split test (all 2^n cut conditions, no structure used)
            z = {(u, A[u]): n // 2 for u in range(n)}; z.update({(u, B[u]): n // 2 - 1 for u in range(n)})
            t0 = time.time()
            print(f'     general split test, l = {n//2}: z/l in the pair polytope (LP): {split(n, z, n // 2, False)}; '
                  f'z is the load of {n//2} pairs (MILP): {split(n, z, n // 2)}  ({time.time()-t0:.0f}s)', flush=True)

# ------------------------------------------------------------------ 2. orders 10 and 12, sampled
def out_arb_with_counts(T, t, rng, tries=200):
    n = len(T)
    for _ in range(tries):
        left = list(t); reached = [0]; seen = {0}; ok = True
        while len(reached) < n:
            cand = [(u, g) for u in reached for g in range(1, n) if left[g - 1] and T[u][g] not in seen]
            if not cand: ok = False; break
            u, g = rng.choice(cand); v = T[u][g]; left[g - 1] -= 1; seen.add(v); reached.append(v)
        if ok: return True
    return False

def random_load(T, rng, conc):
    n = len(T); inv = [T[x].index(0) for x in range(n)]; t = [0] * (n - 1)
    if not conc:
        order = list(range(1, n)); rng.shuffle(order); placed = [0]
        for v in order:
            p = rng.choice(placed); placed.append(v); t[T[inv[v]][p] - 1] += 1
        return tuple(t)
    while True:
        C = rng.sample(range(1, n), rng.choice([2, 2, 3])); S = {0}; fr = [0]
        while fr:
            u = fr.pop()
            for g in C:
                if T[u][g] not in S: S.add(T[u][g]); fr.append(T[u][g])
        if len(S) == n: break
    placed = {0}
    while len(placed) < n:
        v, g = rng.choice([(v, g) for v in range(n) if v not in placed for g in C if T[v][g] in placed])
        placed.add(v); t[g - 1] += 1
    return tuple(t)

def section2(k_random=150, k_conc=120):
    print('=== 2. Regular groups of order 10 and 12: sampled class loads t (t = class counts of an in-arborescence,')
    print('    kept when an out-arborescence with the same counts exists), exact split into n/2 pairs')
    for name, T in order12_10():
        n = len(T); inv = [T[x].index(0) for x in range(n)]
        for conc, k in ((False, k_random), (True, k_conc)):
            if not conc and name in ('Z_10', 'Z_12', 'Z_2 x Z_6'): continue     # done in lcd_ps_p10.py section 7
            rng = random.Random(11 if conc else 5); seen = set(); bad = []; t0 = time.time(); tries = 0; undecided = 0
            while len(seen) < k and tries < 40 * k:
                tries += 1; t = random_load(T, rng, conc)
                if t in seen or not out_arb_with_counts(T, t, rng): continue
                seen.add(t)
                z = {(u, T[u][g]): t[g - 1] for u in range(n) for g in range(1, n) if t[g - 1]}
                st = split(n, z, n // 2)
                if st == 'no': bad.append(t)
                elif st != 'yes': undecided += 1
            print(f'  H={name:10s} n={n}: {len(seen)} {"concentrated" if conc else "random"} class loads, '
                  f'not split into n/2 pairs: {len(bad)}, undecided: {undecided}  ({time.time()-t0:.0f}s)', flush=True)
            for t in bad:
                sup = [(g, t[g - 1]) for g in range(1, n) if t[g - 1]]
                def order(g):
                    x, j = g, 1
                    while x != 0: x = T[x][g]; j += 1
                    return j
                print('     not split: load ' + ', '.join(f'{c} on a class of order {order(g)}' for g, c in sup))

# ------------------------------------------------------------------ 3. order 8, index-2 translates
def index2_subgroups(T):
    n = len(T); m = n // 2
    return [set((0,) + A) for A in itertools.combinations(range(1, n), m - 1)
            if all(T[x][y] in set((0,) + A) for x in (0,) + A for y in (0,) + A)]

def section3():
    print('=== 3. Order 8: is some class load not covered by the translates kQ, k in K, of one pair Q at 1')
    print('    (K of index 2; Q needs, in every class, as many arcs with tail in K as outside)?')
    for name, T in regular_groups():
        n = len(T)
        if n != 8: continue
        inv = [next(y for y in range(n) if T[x][y] == 0) for x in range(n)]; t0 = time.time(); ok_any = None
        per = []
        for K in index2_subgroups(T):
            side = [0 if u in K else 1 for u in range(n)]; Sin = set(); Sout = set(); loads = set()
            for par in labeled_trees(n):
                a = [0] * (2 * n); b = [0] * (2 * n); c = [0] * n
                for v in range(1, n):
                    g = T[inv[v]][par[v]]; a[2 * g + side[v]] += 1; c[g] += 1
                    g2 = T[inv[par[v]]][v]; b[2 * g2 + side[par[v]]] += 1
                Sin.add(tuple(a[2:])); Sout.add(tuple(b[2:])); loads.add(tuple(c[1:]))
            Bm = np.array(sorted(Sout)); w = n ** np.arange(Bm.shape[1], dtype=np.int64)
            codeA = np.sort(np.array(sorted(Sin), dtype=np.int64) @ w); good = set()
            for t in loads:
                rest = np.repeat(np.array(t), 2)[None, :] - Bm; rest = rest[rest.min(axis=1) >= 0]
                if np.isin(rest.astype(np.int64) @ w, codeA).any(): good.add(t)
            per.append(len(good)); ok_any = good if ok_any is None else ok_any | good
        print(f'  H={name:10s}: {len(loads)} class loads; covered via K, per subgroup K of index 2: {per}; '
              f'via some K: {len(ok_any)}  ({time.time()-t0:.0f}s)', flush=True)

# ------------------------------------------------------------------ 4. transitive, not regular
def section4(runs=((6, 3000, 300, 1), (7, 5000, 300, 3), (8, 20000, 300, 2))):
    print('=== 4. Transitive groups that are not regular and have a class of ordered rank pairs not closed under')
    print('    reversal (else T56(c) applies): sampled pairs, exact test of every class load with D_P < D^pm')
    for n, tries, samples, seed in runs:
        rng = random.Random(seed); found = {}
        for _ in range(tries):
            gens = []
            for _ in range(rng.choice([1, 2, 2, 3])):
                p = list(range(n)); rng.shuffle(p); q = tuple(p)
                for _ in range(rng.choice([1, 1, 2, 3, 4]) - 1): q = tuple(p[i] for i in q)
                gens.append(q)
            G = group_closure(gens, cap=5000 if n <= 6 else 3000)
            if G is None or len(G) <= n: continue
            orb = {0}; fr = [0]
            while fr:
                x = fr.pop()
                for g in gens:
                    if g[x] not in orb: orb.add(g[x]); fr.append(g[x])
            if len(orb) < n: continue
            arcs = [(u, v) for u in range(n) for v in range(n) if u != v]
            cid, sizes = orbits(arcs, gens, act_arc)
            if all(cid[(u, v)] == cid[(v, u)] for u, v in arcs): continue
            key = (len(G), tuple(sorted(sizes.values())))
            if key not in found: found[key] = gens
        for (order, csizes), gens in sorted(found.items()):
            arcs = [(u, v) for u in range(n) for v in range(n) if u != v]
            cid, sizes = orbits(arcs, gens, act_arc); seen = {}; t0 = time.time()
            for _ in range(samples):
                r = rng.randrange(n); pi = random_arborescence(n, r, rng); po = random_arborescence(n, r, rng)
                cin = defaultdict(int); cout = defaultdict(int)
                for v, p in pi.items(): cin[cid[(v, p)]] += 1
                for v, p in po.items(): cout[cid[(p, v)]] += 1
                Dp = lcd({c: Fr(cin[c] + cout[c], sizes[c]) for c in sizes})
                Dpm = lcd({**{('i', c): Fr(cin[c], sizes[c]) for c in sizes}, **{('o', c): Fr(cout[c], sizes[c]) for c in sizes}})
                key = tuple(cin[c] + cout[c] for c in sorted(sizes))
                seen[key] = [Dp, min(Dpm, seen[key][1]) if key in seen else Dpm]
            hard = {k: v for k, v in seen.items() if v[0] < v[1]}; bad = 0; und = 0
            for k, (Dp, Dpm) in hard.items():
                z = {a: int(Fr(k[cid[a]], sizes[cid[a]]) * Dp) for a in arcs}
                st = split(n, {a: c for a, c in z.items() if c}, Dp); bad += st == 'no'; und += st == 'undecided'
            print(f'  n={n} |H|={order:3d} class sizes {csizes}: {len(seen)} class loads, {len(hard)} with D_P < every '
                  f'sampled D^pm, not split into D_P pairs: {bad}, undecided: {und}  ({time.time()-t0:.0f}s)', flush=True)

if __name__ == '__main__':
    secs = [a for a in sys.argv[1:] if a.isdigit()] or ['1', '2', '3', '4']
    for s in secs:
        if s == '1': section1(with_s4='s4' in sys.argv)
        else: {'2': section2, '3': section3, '4': section4}[s]()
