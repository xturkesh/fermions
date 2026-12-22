"""
One-sided reducibility (the classes R and L of the census: every diamond Z(m,n) with m >= n reduces,
as for the gates (C.13), (C.14) of the thesis).  The two-class theorem does not cover these lattices,
but the pair condition of the classification theorem still seems to decide:

    conjecture:  every diamond with m >= n is reducible  <=>  none of them contains an obstructed pair

usage: python onesided.py N D M               (all base gates of the census)
       python onesided.py N D M nsample seed  (random base gates, biased towards few gates)
"""
import sys, time
from reducibility import build, reduce
from census import positions, compact
from pairwise import strands_of, bad_pairs
from twoclass import bottom_top_conditions

def sides_of(c, N, M):
    """for the two sides: (all diamonds reducible, none with an obstructed pair, two-class condition everywhere)"""
    out = []
    for keep in (lambda m, n: m >= n, lambda m, n: m <= n):
        red = two = pair = True
        sizes = sorted(((m, n) for m in range(1, M + 1) for n in range(1, M + 1) if keep(m, n)), key=lambda x: (max(x), x[0] + x[1]))
        for m, n in sizes:
            nbr, _ = build(c, N, m, n)
            st = strands_of(nbr)
            sl, su = bottom_top_conditions(st)
            two &= (sl or su); pair &= bad_pairs(st) == 0
            red &= reduce(nbr)[0] == 0
            if not red and not pair:
                break                      # settled: neither property holds on this side
        out.append((red, pair, two if (red or pair) else False))
    return out


if __name__ == "__main__":
    import random
    N, D, M = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time(); seen = set(); tab = {}
    if len(sys.argv) > 4:
        nsamp, seed = int(sys.argv[4]), int(sys.argv[5]); rng = random.Random(seed)
        while len(seen) < nsamp:
            pos = positions(N, D, rng.randrange(2))
            c = compact(sorted(rng.sample(pos, rng.randint(1, min(len(pos), 12)))), N)
            if c is None or c in seen:
                continue
            seen.add(c)
            for key in sides_of(c, N, M):
                tab[key] = tab.get(key, 0) + 1
        head = "N=%d D=%d, %d random base gates (seed %d)" % (N, D, nsamp, seed)
    else:
        for first in (0, 1):
            pos = positions(N, D, first)
            for mask in range(1, 2 ** len(pos)):
                gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
                c = compact(gates, N)
                if c is None or c in seen:
                    continue
                cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
                seen.add(c); seen.add(cm)
                for key in sides_of(c, N, M):
                    tab[key] = tab.get(key, 0) + 1
        head = "N=%d D=%d" % (N, D)
    print("%s, diamonds up to %dx%d, each lattice counted once per side: (all reducible, no obstructed pair, two-class condition everywhere) -> count   (%.0fs)"
          % (head, M, M, time.time() - t0))
    for k in sorted(tab, reverse=True):
        print("    %-22s %6d" % (k, tab[k]))
    print("    mismatches between one-sided reducibility and the pair condition: %d" % sum(v for k, v in tab.items() if k[0] != k[1]))
