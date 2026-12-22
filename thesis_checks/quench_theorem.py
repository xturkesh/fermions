"""
Solvable Bell-pair quenches in pseudoline lattices: test of the exact criterion.

Each Bell pair has a left member (L) and a right member (R).  Claim (proved in the notes from
the pseudoline theorem by unfolding every Bell pair into a crossing in the past):

    for a lattice whose worldlines pairwise meet at most once, the diagrams for ALL single
    cuts at time t are completely reducible
        <=>  up to time t no gate of the SWAP circuit has an L member on its left input and
             an R member on its right input   (no left member overtakes a right member).

For translation-invariant states this is: v(L) <= v* <= v(R) for one v* and every pair, and the
growth rate is then min_v E(v).

usage: python quench_theorem.py examples          the named lattices, all periodic pairings
       python quench_theorem.py census N D [T]    every pseudoline lattice of the census
       python quench_theorem.py random [trials]   non translation-invariant pairings (local re-pairings of solvable ones)
       python quench_theorem.py general           lattices that are NOT pseudoline arrangements (conjecture)
"""
import sys, time, random
from fractions import Fraction
from reducibility import EXAMPLES, worldlines, elt_from_worldlines, reduce, A, B
from quench import build_quench
from quench_scan import matchings, cycle_lcm
from census import positions, compact
from pseudoline import max_meetings


def violation_times(layers, N, S, T, pairs):
    """first layer (1-based) at which a gate has (L, R) on its (left, right) inputs; None if never up to T"""
    W = S * N
    role = [None] * W
    for a, b in pairs:
        d = (b - a) % W
        l, r = (a, b) if d < W - d else (b, a)
        role[l], role[r] = 'L', 'R'
    lab = list(role)
    for tau in range(T):
        for s in range(tau % 2, S, 2):
            off = s * N
            for layer in layers:
                for b in layer:
                    w1, w2 = (off + b) % W, (off + b + 1) % W
                    if lab[w1] == 'L' and lab[w2] == 'R':
                        return tau + 1
                    lab[w1], lab[w2] = lab[w2], lab[w1]
    return None


def all_cuts_reducible(layers, N, S, t, pairs, starts):
    W = S * N
    for start in starts:
        colors = [A] * W
        for k in range(W // 2):
            colors[(start + k) % W] = B
        if reduce(*build_quench(layers, N, S, t, colors, pairs=pairs))[0]:
            return False
    return True


def growth(layers, N, S, t, pairs):
    W = S * N
    colors = [A] * W
    for k in range(W // 2):
        colors[k] = B
    return reduce(*build_quench(layers, N, S, t, colors, pairs=pairs))[1]


def test_lattice(N, layers, T, rates=False):
    """returns (pairings, solvable for all t<=T, mismatches of the criterion over all t<=T, set of rates)"""
    S = 4 * ((T + 3) // 2 + 1) * 2
    W = S * N
    npair = nsolv = mism = 0
    rset = set()
    for shift in range(2 * N):
        for m in matchings(list(range(2 * N))):
            pairs = [((c * 2 * N + shift + a) % W, (c * 2 * N + shift + b) % W) for c in range(S // 2) for a, b in m]
            tv = violation_times(layers, N, S, T, pairs)
            npair += 1
            ok_all = True
            for t in range(1, T + 1):
                red = all_cuts_reducible(layers, N, S, t, pairs, range(2 * N))
                pred = tv is None or t < tv
                if red != pred:
                    mism += 1
                ok_all &= red
            nsolv += ok_all
            if ok_all and rates:
                P = 2 * cycle_lcm(layers, N)
                if 2 * P <= T:
                    rset.add(Fraction(growth(layers, N, S, 2 * P, pairs) - growth(layers, N, S, P, pairs), 2 * P * N))
    return npair, nsolv, mism, rset


def min_elt(layers, N):
    vel, _ = worldlines(layers, N)
    return min(sum(abs(v - u) for u in vel) / (2 * N) for v in vel)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "examples"
    t0 = time.time()
    if mode == "examples":
        lat = dict(EXAMPLES)
        lat.update({'sheared (C.11)': (2, [[1], [0]]), '3-ray asym. {-1,0,1/3}': (3, [[0, 2], [1], [0]]),
                    '3-ray asym. {-1,-1/3,1}': (3, [[0, 2], [1, 3], [0, 2, 4]]),
                    '4-ray asym.': (4, [[0, 2, 4, 6], [1, 3], [2, 4], [1, 3, 5]])})
        for name, (N, layers) in lat.items():
            worst, _ = max_meetings([tuple(l) for l in layers], N)
            if worst > 1 or N > 4:
                continue
            T = min(2 * 2 * cycle_lcm(layers, N), 12)
            npair, nsolv, mism, rset = test_lattice(N, layers, T, rates=True)
            print("%-24s N=%d T=%-2d pairings %4d, solvable %3d, mismatches with the criterion (all t, all cuts) %d ; rates %s, min_v E(v) = %s   (%.0fs)"
                  % (name, N, T, npair, nsolv, mism, sorted(str(r) for r in rset), min_elt(layers, N), time.time() - t0), flush=True)
    elif mode == "census":
        N, D = int(sys.argv[2]), int(sys.argv[3]); T = int(sys.argv[4]) if len(sys.argv) > 4 else 6
        seen = set(); nl = npt = nst = mt = nzero = 0
        for first in (0, 1):
            pos = positions(N, D, first)
            for mask in range(1, 2 ** len(pos)):
                gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
                c = compact(gates, N)
                if c is None or c in seen:
                    continue
                cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
                seen.add(c); seen.add(cm)
                worst, multi = max_meetings(c, N)
                if worst > 1:
                    continue
                npair, nsolv, mism, _ = test_lattice(N, [list(l) for l in c], T)
                nl += 1; npt += npair; nst += nsolv; mt += mism; nzero += nsolv == 0
        print("census N=%d D=%d: %d pseudoline lattices, %d pairings, %d solvable up to T=%d, lattices without solvable pairing %d, mismatches with the criterion %d   (%.0fs)"
              % (N, D, nl, npt, nst, T, nzero, mt, time.time() - t0))
    elif mode == "general":
        # lattices in which worldlines meet more than once: outside the theorem, the criterion is tested gate by gate
        lat = dict(EXAMPLES)
        lat.update({'(C.13)': (2, [[2], [1], [2], [1]])})
        for name, (N, layers) in lat.items():
            worst, _ = max_meetings([tuple(l) for l in layers], N)
            if worst <= 1 or N > 3:
                continue
            npair, nsolv, mism, _ = test_lattice(N, layers, 8)
            print("%-22s N=%d (two worldlines meet up to %d times): %d pairings, %d solvable up to T=8, mismatches with the criterion %d   (%.0fs)"
                  % (name, N, worst, npair, nsolv, mism, time.time() - t0), flush=True)
        rng = random.Random(3)
        for N, D, T, nsample in ((2, 5, 8, None), (3, 6, 5, 140)):
            seen = set(); lats = []
            for first in (0, 1):
                pos = positions(N, D, first)
                for mask in range(1, 2 ** len(pos)):
                    gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
                    c = compact(gates, N)
                    if c is None or c in seen:
                        continue
                    cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
                    seen.add(c); seen.add(cm)
                    if max_meetings(c, N)[0] > 1:
                        lats.append(c)
            if nsample:
                lats = rng.sample(lats, nsample)
            npt = nst = mt = 0
            for c in lats:
                npair, nsolv, mism, _ = test_lattice(N, [list(l) for l in c], T)
                npt += npair; nst += nsolv; mt += mism
            print("census N=%d D=%d: %d NON-pseudoline lattices%s, %d pairings, %d solvable up to T=%d, mismatches with the criterion %d   (%.0fs)"
                  % (N, D, len(lats), " (random sample)" if nsample else "", npt, nst, T, mt, time.time() - t0), flush=True)
    else:
        trials = int(sys.argv[2]) if len(sys.argv) > 2 else 400
        rng = random.Random(5)
        lat = {'DU brickwork': (1, [[0]]), 'Kagome': (2, [[0, 2], [1]]), 'sheared': (2, [[1], [0]]),
               '3-ray': (3, [[0, 2], [1], [0]]), '4-pyramid': (4, [[0, 2, 4, 6], [1, 3, 5], [2, 4], [3]])}
        for name, (N, layers) in lat.items():
            T = 5; S = 4 * ((T + 3) // 2 + 1) * 2; W = S * N
            # periodic pairings that satisfy the criterion up to T: the starting points
            good = []
            for shift in range(2 * N):
                for m in matchings(list(range(2 * N))):
                    pairs = [((c * 2 * N + shift + a) % W, (c * 2 * N + shift + b) % W) for c in range(S // 2) for a, b in m]
                    if violation_times(layers, N, S, T, pairs) is None:
                        good.append(pairs)
            nred = mism = ntest = 0
            for _ in range(trials):
                # a solvable periodic pairing, then a few random local re-pairings: not translation invariant
                partner = {}
                for a, b in rng.choice(good):
                    partner[a] = b; partner[b] = a
                for _ in range(rng.randrange(0, 4)):
                    x = rng.randrange(W); y = (x + rng.randrange(1, 2 * N + 2)) % W
                    px, py = partner[x], partner[y]
                    if px == y:
                        continue
                    if rng.random() < 0.5:
                        partner[x] = y; partner[y] = x; partner[px] = py; partner[py] = px
                    else:
                        partner[x] = py; partner[py] = x; partner[y] = px; partner[px] = y
                pairs = [(a, b) for a, b in partner.items() if a < b]
                if any(min((a - b) % W, (b - a) % W) > 6 * N for a, b in pairs):
                    continue
                t = rng.randrange(1, T + 1)
                tv = violation_times(layers, N, S, t, pairs)
                red = all_cuts_reducible(layers, N, S, t, pairs, range(W // 2))
                nred += red; ntest += 1
                mism += red != (tv is None)
            print("non-periodic pairings, %-12s N=%d ring of %d wires: %d states, %d with all cuts reducible, mismatches with the criterion %d   (%.0fs)"
                  % (name, N, W, ntest, nred, mism, time.time() - t0), flush=True)
