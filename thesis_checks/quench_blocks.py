"""
Finite blocks after a quench from solvable Bell-pair states (pseudoline lattices).

For a half-line the criterion of quench_theorem.py is exact.  For a finite block the extended
diagram has four boundary arcs and the pseudoline theorem does not apply.  Here: for every
periodic state that is solvable for half-lines, every block position and length and every
t <= T, compare the explicit reduction with the simplest obstruction, a pair of Bell partners
that ends entirely inside the block having met a pair that ends entirely outside.

Outcome: that meeting always destroys reducibility (as it must), but it is not the only
mechanism: there are irreducible block diagrams without it.

usage: python quench_blocks.py [T]
"""
import sys, time

from reducibility import EXAMPLES, reduce, A, B
from quench import build_quench
from quench_scan import matchings
from quench_theorem import violation_times
from pseudoline import max_meetings

def strand_data(layers, N, S, T, pairs):
    """final wire of every initial wire and the set of pairs of folded strands that shared a gate, per time"""
    W = S * N
    sid = [None] * W
    for k, (a, b) in enumerate(pairs):
        sid[a] = sid[b] = k
    lab = list(range(W)); met = set(); out = {}
    for tau in range(T):
        for s in range(tau % 2, S, 2):
            off = s * N
            for layer in layers:
                for b in layer:
                    w1, w2 = (off + b) % W, (off + b + 1) % W
                    x, y = sid[lab[w1]], sid[lab[w2]]
                    met.add((x, y) if x < y else (y, x))
                    lab[w1], lab[w2] = lab[w2], lab[w1]
        pos = [0] * W
        for w, l in enumerate(lab):
            pos[l] = w
        out[tau + 1] = (pos, set(met))
    return out, sid

lat = dict(EXAMPLES)
lat.update({'sheared (C.11)': (2, [[1], [0]]), '3-ray asym. {-1,0,1/3}': (3, [[0, 2], [1], [0]]),
            '3-ray asym. {-1,-1/3,1}': (3, [[0, 2], [1, 3], [0, 2, 4]])})
T = int(sys.argv[1]) if len(sys.argv) > 1 else 6
for name, (N, layers) in lat.items():
    if max_meetings([tuple(l) for l in layers], N)[0] > 1 or N > 3:
        continue
    S = 4 * ((T + 3) // 2 + 1) * 2; W = S * N
    t0 = time.time(); ntest = nred = mism = nbadred = ndead = 0; ex = None
    for shift in range(2 * N):
        for m in matchings(list(range(2 * N))):
            pairs = [((c * 2 * N + shift + a) % W, (c * 2 * N + shift + b) % W) for c in range(S // 2) for a, b in m]
            if violation_times(layers, N, S, T, pairs) is not None:
                continue
            data, sid = strand_data(layers, N, S, T, pairs)
            for t in range(1, T + 1):
                pos, met = data[t]
                for start in range(2 * N):
                    for ell in range(1, min(W // 2, 2 * N * (2 * t + 3))):
                        inside = set((start + k) % W for k in range(ell))
                        colors = [B if w in inside else A for w in range(W)]
                        left, _ = reduce(*build_quench(layers, N, S, t, colors, pairs=pairs))
                        kind = {}
                        for k, (a, b) in enumerate(pairs):
                            ia, ib = pos[a] in inside, pos[b] in inside
                            kind[k] = 'II' if (ia and ib) else ('OO' if not (ia or ib) else 'IO')
                        bad = any({kind[x], kind[y]} == {'II', 'OO'} for x, y in met)
                        ntest += 1; nred += left == 0
                        if (left == 0) and bad: nbadred += 1
                        if left and not bad:
                            ndead += 1
                            if ex is None: ex = (shift, m, t, start, ell, left)
    print("%-24s N=%d T=%d: %d block diagrams (solvable states only), %d reducible; reducible with an inside/outside meeting: %d; irreducible without one: %d  (%.0fs) %s"
          % (name, N, T, ntest, nred, nbadred, ndead, time.time() - t0, ex if ex else ""), flush=True)
