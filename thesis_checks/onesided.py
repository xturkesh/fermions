"""
One-sided reducibility (the classes R and L of the census: every diamond Z(m,n) with m >= n reduces,
as for the gates (C.13), (C.14) of the thesis).  The two-class theorem does not cover these lattices,
but the pair condition of the classification theorem still seems to decide:

    conjecture:  every diamond with m >= n is reducible  <=>  none of them contains an obstructed pair

usage: python onesided.py N D M
"""
import sys, time
from reducibility import build, reduce
from census import positions, compact
from pairwise import strands_of, bad_pairs
from twoclass import bottom_top_conditions

if __name__ == "__main__":
    N, D, M = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time(); seen = set(); tab = {}
    for first in (0, 1):
        pos = positions(N, D, first)
        for mask in range(1, 2 ** len(pos)):
            gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
            c = compact(gates, N)
            if c is None or c in seen:
                continue
            cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
            seen.add(c); seen.add(cm)
            for side, keep in (("m>=n", lambda m, n: m >= n), ("m<=n", lambda m, n: m <= n)):
                red = two = pair = True
                for m in range(1, M + 1):
                    for n in range(1, M + 1):
                        if not keep(m, n):
                            continue
                        nbr, _ = build(c, N, m, n)
                        st = strands_of(nbr)
                        sl, su = bottom_top_conditions(st)
                        two &= (sl or su); pair &= bad_pairs(st) == 0
                        red &= reduce(nbr)[0] == 0
                tab[(red, pair, two)] = tab.get((red, pair, two), 0) + 1
    print("N=%d D=%d, diamonds up to %dx%d, each lattice counted once per side: (all reducible, no obstructed pair, two-class condition everywhere) -> count   (%.0fs)"
          % (N, D, M, M, time.time() - t0))
    for k in sorted(tab, reverse=True):
        print("    %-22s %6d" % (k, tab[k]))
    print("    mismatches between one-sided reducibility and the pair condition: %d" % sum(v for k, v in tab.items() if k[0] != k[1]))
