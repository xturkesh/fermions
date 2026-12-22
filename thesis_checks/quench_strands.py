"""
Bell-pair quenches: which solvable states are explained by the pseudoline theorem?

A Bell pair joins two worldlines of the SWAP circuit into one "folded" strand with both ends on
the final time slice.  If the folded strands are simple and pairwise meet at most once, the
theorem of the notes gives S_A = N_ab log d for every interval A and every time (two arcs).
For each translation-invariant pairing we record
   solvable   : completely reducible for a single cut (half of a large ring), all t <= T
   pseudo     : folded strands simple and pairwise meeting at most once
   interval   : completely reducible for every finite block (both cuts interacting), all t <= T
usage: python quench_strands.py [lattice names]
"""
import sys, time, json
from reducibility import EXAMPLES
from quench import block_entropy
from quench_scan import matchings, cycle_lcm


def folded_meetings(layers, N, S, T, pairs):
    """(self-crossing?, max number of gates shared by two different folded strands) up to T layers"""
    W = S * N
    sid = [None] * W
    for k, (a, b) in enumerate(pairs):
        sid[a] = sid[b] = k
    lab = list(sid)
    cnt = {}; worst = 0; selfx = False
    for tau in range(T):
        for s in range(tau % 2, S, 2):
            off = s * N
            for layer in layers:
                for b in layer:
                    w1, w2 = (off + b) % W, (off + b + 1) % W
                    x, y = lab[w1], lab[w2]
                    if x == y:
                        selfx = True
                    else:
                        key = (x, y) if x < y else (y, x)
                        k = cnt.get(key, 0) + 1; cnt[key] = k
                        if k > worst:
                            worst = k
                    lab[w1], lab[w2] = y, x
    return selfx, worst


def analyse(name, N, layers, Tcap=14):
    P = 2 * cycle_lcm(layers, N)
    T = min(2 * P + 2, Tcap)
    S = 4 * ((T + 3) // 2 + 1) * 2
    W = S * N
    tab = {}; ex = {}
    t0 = time.time()
    for shift in range(2 * N):
        for m in matchings(list(range(2 * N))):
            pairs = [((c * 2 * N + shift + a) % W, (c * 2 * N + shift + b) % W) for c in range(S // 2) for a, b in m]
            solv = all(block_entropy(layers, N, S, t, W // 2, pairs=pairs)[0] == 0 for t in range(1, T + 1))
            selfx, worst = folded_meetings(layers, N, S, T, pairs)
            pseudo = (not selfx) and worst <= 1
            interval = None
            if solv:                           # finite blocks of every length and position, all times
                interval = True
                for t in range(1, T + 1):
                    for ell in range(1, 4 * N * (t + 1) + 1):
                        for start in range(2 * N):
                            if block_entropy(layers, N, S, t, ell, start=start, pairs=pairs)[0]:
                                interval = False; break
                        if not interval:
                            break
                    if not interval:
                        break
            key = (solv, pseudo, interval)
            tab[key] = tab.get(key, 0) + 1
            ex.setdefault(key, (shift, m, selfx, worst))
    print("%-24s N=%d T=%d (%.0fs)   (single cut solvable, folded strands pseudo-segments, every finite block solvable) -> count" % (name, N, T, time.time() - t0))
    for k in sorted(tab, key=str):
        print("     %-22s %5d   e.g. shift %d pairs %s  (self-crossing %s, max meetings %d)" % ((k, tab[k]) + ex[k]))
    sys.stdout.flush()
    return {str(k): v for k, v in tab.items()}


if __name__ == "__main__":
    lat = dict(EXAMPLES)
    lat.update({'sheared (C.11)': (2, [[1], [0]]),
                '3-ray asym. {-1,0,1/3}': (3, [[0, 2], [1], [0]]),
                '3-ray asym. {-1,-1/3,1}': (3, [[0, 2], [1, 3], [0, 2, 4]]),
                '4-ray asym.': (4, [[0, 2, 4, 6], [1, 3], [2, 4], [1, 3, 5]])})
    which = sys.argv[1:] or ['DU brickwork (6.3)', 'Kagome (6.4)', 'sheared (C.11)', '3-ray asym. {-1,0,1/3}', '3-ray asym. {-1,-1/3,1}']
    out = {}
    for name in which:
        N, layers = lat[name]
        out[name] = analyse(name, N, layers)
    json.dump(out, open("quench_strands.json", "w"), indent=1)
