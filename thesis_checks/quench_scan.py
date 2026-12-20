"""
Systematic scan of Bell-pair product states for which the quench is completely reducible.

For a lattice with base gate on 2N wires we consider every translation-invariant pairing with
period 2N wires (all perfect matchings of a window of 2N consecutive wires, for every position
of the window).  A = half of a large ring, so the two cuts are independent; the quench is
called solvable if the diagram is completely reducible for all t <= T.  The asymptotic
growth rate is reported in units of N log d per layer and per cut, to be compared with
v_E = E(0) of the entanglement line tension.
"""
import sys, time, json
from math import gcd
from fractions import Fraction
from reducibility import worldlines, elt_from_worldlines, EXAMPLES
from quench import block_entropy


def matchings(items):
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        rest = items[1:k] + items[k + 1:]
        for m in matchings(rest):
            yield [(a, items[k])] + m


def cycle_lcm(layers, N):
    vel, perm = worldlines(layers, N)
    seen, L = set(), 1
    for w0 in range(2 * N):
        if w0 in seen:
            continue
        w, n = w0, 0
        while True:
            seen.add(w); p = perm[w]; w = p + N if p < N else p - N; n += 1
            if w == w0:
                break
        L = L * n // gcd(L, n)
    return L


def scan(name, N, layers, Tpre=4, verbose=True):
    P = 2 * cycle_lcm(layers, N)                 # period of the growth pattern (layers)
    T = 2 * P + 2
    S = 4 * ((T + 3) // 2 + 1) * 2               # ring of S q-sites, S/2 even, no overlap of light cones
    Ssmall = 4 * ((Tpre + 3) // 2 + 1) * 2
    vel, _ = worldlines(layers, N); rays, vE = elt_from_worldlines(vel, N)
    rates, nsolv, ntot, t0, best = {}, 0, 0, time.time(), None
    for shift in range(2 * N):
        for m in matchings(list(range(2 * N))):
            ntot += 1
            def pairs_for(Sx):
                W = Sx * N
                return [((c * 2 * N + shift + a) % W, (c * 2 * N + shift + b) % W) for c in range(Sx // 2) for a, b in m]
            # cheap prefilter on a small ring
            ok = True
            for t in range(1, Tpre + 1):
                if block_entropy(layers, N, Ssmall, t, Ssmall * N // 2, pairs=pairs_for(Ssmall))[0]:
                    ok = False; break
            if not ok:
                continue
            vals = []
            for t in range(0, T + 1):
                left, nab = block_entropy(layers, N, S, t, S * N // 2, pairs=pairs_for(S))
                if left:
                    ok = False; break
                vals.append(nab)
            if not ok:
                continue
            nsolv += 1
            rate = Fraction(vals[2 * P] - vals[P], 2 * P * N)          # per cut, per layer, units of N log d
            rates[rate] = rates.get(rate, 0) + 1
            nn = all(abs(a - b) in (1, 2 * N - 1) for a, b in m)
            if best is None or (rate, nn) > (best[0], best[3]):
                best = (rate, shift, m, nn, vals[:P + 3])
    if verbose:
        print("%-22s N=%d  v_E=%-4s rays=%s" % (name, N, vE, [(str(v), k) for v, k in rays]))
        print("    Bell pairings tested %d, solvable %d (T=%d layers, %.0fs); rates (x N log d per layer per cut) -> count: %s"
              % (ntot, nsolv, T, time.time() - t0, {str(k): v for k, v in sorted(rates.items())}))
        if best:
            print("    fastest solvable pairing: rate %s, window shift %d, pairs %s%s ; S(t)/log d (two cuts) = %s"
                  % (best[0], best[1], best[2], " (nearest neighbours)" if best[3] else "", best[4]), flush=True)
    return dict(name=name, N=N, vE=str(vE), ntot=ntot, nsolv=nsolv, rates={str(k): v for k, v in rates.items()},
                best=None if best is None else dict(rate=str(best[0]), shift=best[1], pairs=best[2], S=best[4]))


if __name__ == "__main__":
    lat = dict(EXAMPLES)
    lat.update({'sheared (C.11)': (2, [[1], [0]]),
                '3-ray asym. {-1,0,1/3}': (3, [[0, 2], [1], [0]]),
                '3-ray asym. {-1,-1/3,1}': (3, [[0, 2], [1, 3], [0, 2, 4]]),
                '4-ray asym.': (4, [[0, 2, 4, 6], [1, 3], [2, 4], [1, 3, 5]])})
    which = sys.argv[1:] or [k for k, v in lat.items() if v[0] <= 4]
    out = []
    for name in which:
        N, layers = lat[name]
        out.append(scan(name, N, layers))
    json.dump(out, open('quench_scan_%s.json' % ("all" if len(which) > 1 else which[0].split()[0]), 'w'))
