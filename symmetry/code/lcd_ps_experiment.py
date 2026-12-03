#!/usr/bin/env python3
"""LCD repacking under packet spraying (Proposition T56, open problem P10): evidence, not proof.
4. Classes of random pairs (in- and out-arborescence on different trees, common root) under rank
   groups: D_comb = LCD of the combined arc load (necessary, T56(a)) vs D_split = LCD of the in- and
   out-loads separately (always enough, T56(b)); exact integer test whether D_comb pairs suffice.
5. Integer decomposition property of the pair polytope Pi: random walk over integer points of l*Pi
   (unit moves accepted when z/l stays in Pi, by LP) with the exact integer split test at each.
The split test (lcd_ps.py) is exact by Edmonds' branching theorem with prescribed roots.
Usage: python3 lcd_ps_experiment.py   (about 3 minutes)"""
import itertools, math, random, sys, time
from collections import defaultdict
from lcd_core import orbits, act_arc, lcd
from lcd_ps import *

def perm_from(fn, n): return tuple(fn(i) for i in range(n))

def groups(n):
    cyc = perm_from(lambda i: (i + 1) % n, n); ref = perm_from(lambda i: (-i) % n, n)
    swp = perm_from(lambda i: {0: 1, 1: 0}.get(i, i), n)
    out = [('Z_n', [cyc]), ('D_n', [cyc, ref]), ('S_n', [cyc, swp])]
    if n & (n - 1) == 0:
        d = n.bit_length() - 1
        out.append(('Z_2^d', [perm_from(lambda x, b=b: x ^ (1 << b), n) for b in range(d)]))
    if n == 6: out.append(('Z_2 x Z_3 (= Z_6)', [perm_from(lambda i: (i + 3) % 6, 6), perm_from(lambda i: (i + 2) % 6, 6)]))
    return out

def section4(rng, trials=12):
    print('=== 4. PS: classes of random pairs (in- and out-arborescence on different trees, common root)')
    print('    D_comb = LCD of the combined arc load, D_split = LCD of in- and out-loads separately;')
    print('    "comb ok" = the combined load times D_comb splits into D_comb pairs (exact integer test)')
    for n in (4, 5, 6, 7, 8):
        arcs = [(u, v) for u in range(n) for v in range(n) if u != v]
        for gname, gens in groups(n):
            cid, sizes = orbits(arcs, gens, act_arc)
            stats = defaultdict(int); worst = None
            for t in range(trials):
                r = rng.randrange(n)
                pi = random_arborescence(n, r, rng); po = random_arborescence(n, r, rng)
                y, yi, yo = class_load_pair(pi, po, cid, sizes)
                Dc = lcd(y); Ds = lcd(yi) * lcd(yo) // math.gcd(lcd(yi), lcd(yo))
                z = {a: int(v * Dc) for a, v in y.items()}
                ok = decomposable(n, z, Dc)
                stats['trials'] += 1; stats['comb<split'] += Dc < Ds; stats['comb ok'] += ok
                if not ok: print('   FAILURE', n, gname, pi, po, Dc, Ds)
                stats['sumDc'] += Dc; stats['sumDs'] += Ds
            print(f'  n={n} H={gname:18s} classes={len(sizes):3d} trials={stats["trials"]} '
                  f'D_comb<D_split in {stats["comb<split"]}, comb ok in {stats["comb ok"]}/{stats["trials"]}, '
                  f'mean D_comb={stats["sumDc"]/trials:.1f} mean D_split={stats["sumDs"]/trials:.1f}', flush=True)

def section5(rng, n, l, steps):
    arcs = [(u, v) for u in range(n) for v in range(n) if u != v]
    z = defaultdict(int)
    for j in range(l):
        r = rng.randrange(n)
        for a, c in pair_arcs(random_arborescence(n, r, rng), random_arborescence(n, r, rng)).items(): z[a] += c
    visited = set(); fails = 0; members = 0; t0 = time.time()
    for s in range(steps):
        a = rng.choice([a for a in arcs if z[a] > 0]); b = rng.choice(arcs)
        if a == b: continue
        z2 = dict(z); z2[a] -= 1; z2[b] = z2.get(b, 0) + 1
        if not in_pair_polytope(n, z2, l): continue
        z = defaultdict(int, z2); key = tuple(z[a] for a in arcs)
        if key in visited: continue
        visited.add(key); members += 1
        if not decomposable(n, z, l):
            fails += 1; print('   IDP FAILURE', n, l, {a: c for a, c in z.items() if c})
    print(f'  n={n} l={l}: {members} distinct integer points of l*Pi visited, IDP failures: {fails} '
          f'({time.time()-t0:.0f}s)', flush=True)

if __name__ == '__main__':
    rng = random.Random(7)
    section4(rng)
    print('=== 5. Pair polytope: random walk over integer points of l*Pi (exact integer split test at each)')
    for n, l, steps in ((5, 2, 3000), (5, 3, 3000), (6, 2, 3000), (6, 3, 2000), (7, 2, 1500), (7, 3, 1000)):
        section5(rng, n, l, steps)
