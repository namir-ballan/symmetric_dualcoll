#!/usr/bin/env python3
"""P10 evidence (exhaustive): does the PS pair polytope Pi = conv{1_Rin + 1_Dout : common root}
have the integer decomposition property for small n and l?  Logical level only (complete
digraph on n ranks).  Every integer vector z with sum 2l(n-1) and entries <= 2l is generated;
those passing necessary cut tests and not a sum of l pair vectors are tested for z/l in Pi by LP.
A hit would be an integer point of l*Pi that is not a sum of l pairs.  Evidence only.
Usage: python3 lcd_pair_idp_exhaustive.py   (runs n=3, l=2,3,4 and n=4, l=2,3; about 10 minutes)"""
import itertools, sys, time
import numpy as np
from scipy.optimize import linprog

def arborescences(n, r):
    """all spanning arborescences of K_n rooted at r, as parent maps (parent[r] = -1)"""
    res = []
    others = [v for v in range(n) if v != r]
    for par in itertools.product(range(n), repeat=len(others)):
        p = [-1] * n
        if any(q == v for v, q in zip(others, par)): continue
        for v, q in zip(others, par): p[v] = q
        good = True
        for v in others:
            seen = set(); w = v
            while w != r:
                if w in seen: good = False; break
                seen.add(w); w = p[w]
            if not good: break
        if good: res.append(tuple(p))
    return res

def pair_vectors(n):
    arcs = [(u, v) for u in range(n) for v in range(n) if u != v]
    aidx = {a: i for i, a in enumerate(arcs)}
    vecs = set()
    for r in range(n):
        A = arborescences(n, r)
        for pin in A:
            vin = [0] * len(arcs)
            for v in range(n):
                if v != r: vin[aidx[(v, pin[v])]] += 1          # child -> parent (reduce)
            for pout in A:
                vv = list(vin)
                for v in range(n):
                    if v != r: vv[aidx[(pout[v], v)]] += 1     # parent -> child (broadcast)
                vecs.add(tuple(vv))
    return arcs, sorted(vecs)

def in_polytope(z, l, V):
    V = np.array(V, dtype=float).T
    m = V.shape[1]
    A_eq = np.vstack([V, np.ones((1, m))])
    b_eq = np.concatenate([np.array(z, dtype=float) / l, [1.0]])
    res = linprog(np.zeros(m), A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * m, method='highs')
    return res.status == 0

def all_compositions(total, parts, cap):
    cur = np.zeros((1, 0), dtype=np.int8); rem = np.array([total])
    for p in range(parts):
        left = parts - p - 1; rows = []; rems = []
        for v in range(cap + 1):
            ok = (rem >= v) & (rem - v <= left * cap)
            if not ok.any(): continue
            rows.append(np.hstack([cur[ok], np.full((ok.sum(), 1), v, dtype=np.int8)]))
            rems.append(rem[ok] - v)
        cur = np.vstack(rows); rem = np.concatenate(rems)
    return cur[rem == 0]

def run(n, l):
    t0 = time.time()
    arcs, V = pair_vectors(n); m = len(arcs); cap = 2 * l; total = 2 * l * (n - 1)
    masks = []
    for k in range(1, n):
        for X in itertools.combinations(range(n), k):
            Xs = set(X)
            out = np.array([1 if (u in Xs and v not in Xs) else 0 for u, v in arcs], dtype=np.int16)
            inn = np.array([1 if (v in Xs and u not in Xs) else 0 for u, v in arcs], dtype=np.int16)
            ins = np.array([1 if (u in Xs and v in Xs) else 0 for u, v in arcs], dtype=np.int16)
            masks.append((out, inn, ins, k))
    Vn = np.array(V, dtype=np.int8)
    S = {v.tobytes() for v in Vn}
    for _ in range(l - 1):
        nxt = set()
        for b in S:
            a = np.frombuffer(b, dtype=np.int8)
            for row in (a + Vn): nxt.add(row.tobytes())
        S = nxt
    surv = 0; rest = []
    for head in itertools.product(range(cap + 1), repeat=2):
        r = total - sum(head)
        if r < 0 or r > (m - 2) * cap: continue
        tail = all_compositions(r, m - 2, cap)
        if len(tail) == 0: continue
        Z = np.hstack([np.tile(np.array(head, dtype=np.int8), (len(tail), 1)), tail]).astype(np.int16)
        keep = np.ones(len(Z), dtype=bool)
        for out, inn, ins, k in masks:   # each pair crosses every cut both ways; forests inside X
            keep &= (Z @ out >= l) & (Z @ inn >= l) & (Z @ ins <= 2 * l * (k - 1))
        Z = Z[keep].astype(np.int8); surv += len(Z)
        rest += [z for z in Z if z.tobytes() not in S]
    bad = 0
    for z in rest:
        if in_polytope(list(z), l, V):
            bad += 1
            if bad <= 5: print('   IDP FAILURE:', {a: int(c) for a, c in zip(arcs, z) if c}, flush=True)
    print(f'  n={n} l={l}: {len(V)} pair vectors, {len(S)} sums of {l}; {surv} integer points pass the cut '
          f'tests, {len(rest)} of them are not sums of {l} pairs; of those, in l*Pi: {bad}  ({time.time()-t0:.0f}s)',
          flush=True)

if __name__ == '__main__':
    print('=== P10, exhaustive: integer points of l*Pi that are not sums of l pairs')
    for n, l in ((3, 2), (3, 3), (3, 4), (4, 2), (4, 3)):
        run(n, l)
