import sys
from find_regular_group import *
for mk in [lambda: torus((16,16)), lambda: hypercube(9), lambda: fattree(12), lambda: torus((8,8,8)), lambda: fattree(16)]:
    r = run(mk(), budget=20000)
    print(f"{r['name'][:40]:40s} n={r['n']:5d} N={r['N']:5d} |A|={r['size']:5d} regular={r['regular']} abelian={r['abelian']} "
          f"factors={'x'.join(map(str, r['cyc']))} m_A={r['mA']} m_CR={r['mCR']} refinements={r['refinements']} dead={r['dead_ends']} sec={r['secs']:.1f}", flush=True)
