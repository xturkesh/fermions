"""
Complete reducibility as a property of PAIRS of worldlines.

A diagram of dual-unitary gates in a disc, with the boundary split in two arcs carrying the
permutation states a and b, is a set of strands (worldlines of the associated SWAP circuit) that
cross at the gates.  A gate is removed when two adjacent legs carry the same state.

Tested here:   the diagram is completely reducible
       <=>     every PAIR of strands, taken alone, is reducible
       <=>     no two strands that cross at least twice enter through different lower arcs AND
               leave through different upper arcs   (for strands that are monotone in time).

Outcome: the pair condition is NECESSARY (never violated) but NOT sufficient: two lenses can block each
other.  For circuits in which any two strands meet at most once the diagram is always reducible, for
every position of the two arcs (the pseudoline theorem of the notes).

usage: python pairwise.py census N D [M]             all base gates of the census, diamonds up to M x M
       python pairwise.py random n depth trials [seed]     random circuits, random position of the two arcs
       python pairwise.py nodouble n depth trials [seed]   the same, without double gates on a pair of strands
       python pairwise.py pseudo n depth trials [seed]     random circuits in which two strands meet at most once
"""
import sys, time, random
from reducibility import build, reduce, A, B
from census import positions, compact


def strands_of(nbr):
    """strands of a diagram given by its port table: list of (label_in, label_out, [gates])"""
    out = []
    ng = len(nbr) // 4
    for g in range(ng):
        for p in (0, 1):
            e = nbr[4 * g + p]
            if e >= 0:
                continue
            gates, gg, pp = [], g, p
            while True:
                gates.append(gg)
                q = nbr[4 * gg + (3 if pp == 0 else 2)]
                if q < 0:
                    out.append((e, q, gates)); break
                gg, pp = q // 4, q % 4
    return out


def bad_pairs(strs):
    """pairs of strands that cross at least twice, with different labels below and different labels above"""
    where = {}
    for i, (_, _, gates) in enumerate(strs):
        for g in gates:
            where.setdefault(g, []).append(i)
    cnt = {}
    for g, (i, j) in where.items():
        cnt[(i, j) if i < j else (j, i)] = cnt.get((i, j) if i < j else (j, i), 0) + 1
    bad = 0
    for (i, j), k in cnt.items():
        if k >= 2 and strs[i][0] != strs[j][0] and strs[i][1] != strs[j][1]:
            bad += 1
    return bad


def circuit_table(n, gates, lab_in, lab_out):
    """port table of a circuit on n wires; gates = list of bonds b (gate on wires b, b+1), bottom first"""
    nbr = []
    ends = list(lab_in)
    for b in gates:
        g = len(nbr) // 4
        nbr.extend([None] * 4)
        for p, w in ((0, b), (1, b + 1)):
            e = ends[w]
            nbr[4 * g + p] = e
            if e >= 0:
                nbr[e] = 4 * g + p
        ends[b], ends[b + 1] = 4 * g + 2, 4 * g + 3
    for w, e in enumerate(ends):
        if e >= 0:
            nbr[e] = lab_out[w]
    return nbr


def two_arc_labels(n, c1, c2):
    """boundary points in cyclic order: bottom wires 0..n-1, then top wires n-1..0; arc a = points c1..c2-1"""
    lab = [A if c1 <= k < c2 else B for k in range(2 * n)]
    return lab[:n], lab[n:][::-1]


def random_circuit(n, ng, rng, pseudo=False, nodouble=False):
    """random list of bonds; pseudo: any two strands meet at most once; nodouble: no two consecutive gates on a pair"""
    lab = list(range(n)); met = set(); last = {}; gates = []
    tries = 0
    while len(gates) < ng and tries < 50 * ng:
        tries += 1
        b = rng.randrange(n - 1)
        x, y = lab[b], lab[b + 1]
        key = (x, y) if x < y else (y, x)
        if pseudo and key in met:
            continue
        if nodouble and last.get(x) == key and last.get(y) == key:
            continue
        met.add(key); last[x] = last[y] = key
        lab[b], lab[b + 1] = y, x
        gates.append(b)
    return gates


if __name__ == "__main__":
    mode = sys.argv[1]
    t0 = time.time()
    if mode == "census":
        N, D = int(sys.argv[2]), int(sys.argv[3]); M = int(sys.argv[4]) if len(sys.argv) > 4 else 5
        seen = set(); ntot = ndiag = nred = nbadred = ndead = 0; ex = []
        for first in (0, 1):
            pos = positions(N, D, first)
            for mask in range(1, 2 ** len(pos)):
                gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
                c = compact(gates, N)
                if c is None or c in seen:
                    continue
                cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
                seen.add(c); seen.add(cm); ntot += 1
                for m in range(1, M + 1):
                    for n in range(1, M + 1):
                        nbr, _ = build(c, N, m, n)
                        pair_ok = bad_pairs(strands_of(nbr)) == 0
                        left, _ = reduce(nbr)
                        ndiag += 1; nred += left == 0
                        nbadred += (left == 0) and not pair_ok
                        if left and pair_ok:
                            ndead += 1
                            if len(ex) < 3:
                                ex.append((c, m, n, left))
        print("census N=%d D=%d M=%d: %d base gates, %d diagrams, %d reducible; reducible WITH an obstructed pair: %d (must be 0); "
              "irreducible WITHOUT any obstructed pair: %d   (%.0fs)" % (N, D, M, ntot, ndiag, nred, nbadred, ndead, time.time() - t0))
        for e in ex:
            print("     e.g. base gate %s, diagram %d x %d: %d gates left" % e)
    else:
        n, depth, trials = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
        pseudo = mode == "pseudo"; nodouble = mode == "nodouble"
        nred = nbadred = ndead = 0; best = None
        for _ in range(trials):
            gates = random_circuit(n, rng.randint(1, depth), rng, pseudo, nodouble)
            c1, c2 = sorted(rng.sample(range(2 * n + 1), 2))
            lab_in, lab_out = two_arc_labels(n, c1, c2)
            nbr = circuit_table(n, gates, lab_in, lab_out)
            pair_ok = bad_pairs(strands_of(nbr)) == 0
            left, _ = reduce(nbr)
            nred += left == 0
            nbadred += (left == 0) and not pair_ok
            if left and pair_ok:
                ndead += 1
                if best is None or len(gates) < len(best[0]):
                    best = (gates, c1, c2, left)
        kind = {"pseudo": "pseudoline circuits (any two strands meet at most once)", "nodouble": "circuits without double gates", "random": "random circuits"}[mode]
        print("%s, n=%d wires, up to %d gates, random position of the two arcs, %d trials: %d reducible; reducible WITH an obstructed pair: %d (must be 0); "
              "irreducible WITHOUT any obstructed pair: %d   (%.0fs)" % (kind, n, depth, trials, nred, nbadred, ndead, time.time() - t0))
        if best:
            print("     smallest such diagram found: gates on bonds %s, arc a = boundary points %d..%d (bottom wires 0..n-1 then top wires n-1..0), %d gates left" % (best[0], best[1], best[2] - 1, best[3]))
