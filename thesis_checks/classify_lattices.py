"""
Classification of completely reducible spacetime lattices (notes, Sec. 5).

Theorem: a brickwork lattice of base gates is completely reducible
     <=>  any two worldlines of its SWAP circuit that meet more than once move through the same
          base gates at all times ("travel together").

This file checks the statement against the explicit reduction of the diamonds Z(m,n), for every
base gate of the census.  The criterion is evaluated directly on the infinite lattice (a window
without wrap-around): no diamond is involved.

usage: python classify_lattices.py N D [M]       M = size of the largest diamond reduced
"""
import sys, time
from census import positions, compact, classify


def travel_together_criterion(layers, N):
    """True iff every pair of worldlines that meets at least twice has the same base-gate history.
    Returns (criterion, largest number of meetings of a pair, pseudoline?)"""
    T = 8 * N + 8
    S = 2 * T + 6
    W = S * N
    lab = list(range(W))
    count = {}
    hist = [[] for _ in range(W)]                 # base gate (site index) visited at each layer
    for tau in range(T):
        for s in range(tau % 2, S, 2):
            off = s * N
            for k in range(2 * N):
                hist[lab[(off + k) % W]].append(s)
            for layer in layers:
                for b in layer:
                    w1, w2 = (off + b) % W, (off + b + 1) % W
                    a, c = lab[w1], lab[w2]
                    key = (a, c) if a < c else (c, a)
                    count[key] = count.get(key, 0) + 1
                    lab[w1], lab[w2] = c, a
    ok = True; worst = 0
    for (a, c), k in count.items():
        worst = max(worst, k)
        if k >= 2 and hist[a] != hist[c]:
            ok = False
    return ok, worst, worst <= 1


if __name__ == "__main__":
    N, D = int(sys.argv[1]), int(sys.argv[2]); M = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    t0 = time.time(); seen = set(); tab = {}; ex = {}
    for first in (0, 1):
        pos = positions(N, D, first)
        for mask in range(1, 2 ** len(pos)):
            gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
            c = compact(gates, N)
            if c is None or c in seen:
                continue
            cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
            seen.add(c); seen.add(cm)
            crit, worst, pseudo = travel_together_criterion(c, N)
            cr = classify(c, N, M) == 'CR'
            key = (cr, crit, pseudo)
            tab[key] = tab.get(key, 0) + 1
            ex.setdefault(key, c)
    print("N=%d D=%d, diamonds up to %dx%d: base gates by (completely reducible, criterion, pseudoline)   (%.0fs)" % (N, D, M, M, time.time() - t0))
    mism = 0
    for k in sorted(tab, reverse=True):
        print("    %-22s %6d    e.g. %s" % (k, tab[k], [list(l) for l in ex[k]]))
        if k[0] != k[1]:
            mism += tab[k]
    print("    mismatches between complete reducibility and the criterion: %d" % mism)
