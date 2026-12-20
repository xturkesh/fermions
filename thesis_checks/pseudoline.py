"""
Test of a geometric criterion for complete reducibility (the thesis asks for one,
Sec. 6.6):   a spacetime lattice of DU gates is completely reducible
        <=>  its worldlines form a pseudoline arrangement, i.e. no two worldlines
             of the associated SWAP circuit meet in more than one gate.

usage: python pseudoline.py N D [M]
"""
import sys, time
from census import positions, compact, classify


def max_meetings(layers, N):
    """largest number of gates shared by a pair of worldlines (window of the infinite lattice)"""
    T = 8 * N + 4                       # base layers
    S = 2 * T + 6                       # q-sites on a ring (even), large enough to avoid wrap-around
    W = S * N
    lab = list(range(W))                # lab[w] = particle currently on wire w
    count = {}
    worst = 0
    lastgate = [None] * W               # last partner label seen on each wire
    multi = False
    for tau in range(T):
        for s in range(tau % 2, S, 2):
            off = s * N
            for layer in layers:
                for b in layer:
                    w1, w2 = (off + b) % W, (off + b + 1) % W
                    a, c = lab[w1], lab[w2]
                    key = (a, c) if a < c else (c, a)
                    k = count.get(key, 0) + 1
                    count[key] = k
                    if k > worst:
                        worst = k
                    if lastgate[w1] == key and lastgate[w2] == key:
                        multi = True            # two consecutive gates on the same pair of wires
                    lastgate[w1] = lastgate[w2] = key
                    lab[w1], lab[w2] = c, a
    return worst, multi


if __name__ == "__main__":
    N, D = int(sys.argv[1]), int(sys.argv[2])
    M = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    seen = set(); tab = {}; t0 = time.time(); bad = []
    for first in (0, 1):
        pos = positions(N, D, first)
        for mask in range(1, 2 ** len(pos)):
            gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
            c = compact(gates, N)
            if c is None or c in seen:
                continue
            cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
            seen.add(c); seen.add(cm)
            cls = classify(c, N, M)
            worst, multi = max_meetings(c, N)
            pl = worst <= 1
            tab[(cls, pl, multi)] = tab.get((cls, pl, multi), 0) + 1
            if (cls == 'CR') != pl and not multi and len(bad) < 12:
                bad.append((cls, pl, [list(l) for l in c]))
    print("N=%d D=%d M=%d (%.0fs): (class, pseudoline, has-double-edge) -> count" % (N, D, M, time.time() - t0))
    for k in sorted(tab):
        print("   ", k, tab[k])
    print("   mismatches CR <-> pseudoline among lattices without double edges:", bad if bad else "none")
