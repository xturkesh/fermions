"""
Census of base gates: enumerate all subsets of a depth-D brickwork on 2N wires,
compact them to a canonical form, classify by complete reducibility and record
the worldline (ray) structure / entanglement line tension.

usage: python census.py N D [M]
"""
import sys, itertools, time, json
from fractions import Fraction
from reducibility import Z, worldlines, elt_from_worldlines, mirror


def positions(N, D, first):
    pos = []
    for l in range(D):
        par = (first + l) % 2
        for b in range(par, 2 * N - 1, 2):
            pos.append((l, b))
    return pos


def compact(gates, N):
    """gates: list of (layer, bond) sorted by layer -> canonical layered form, or None if a bond is doubled"""
    depth = [0] * (2 * N)
    last = [None] * (2 * N)
    layers = {}
    for l, b in sorted(gates):
        if last[b] is not None and last[b] == last[b + 1]:
            return None                                   # two consecutive gates on the same bond
        dd = max(depth[b], depth[b + 1]) + 1
        depth[b] = depth[b + 1] = dd
        last[b] = last[b + 1] = (l, b)
        layers.setdefault(dd, []).append(b)
    return tuple(tuple(sorted(layers[k])) for k in sorted(layers))


def classify(layers, N, M):
    okR = okL = True
    sizes = sorted(((m, n) for m in range(1, M + 1) for n in range(1, M + 1)), key=lambda x: (x[0] + x[1], x))
    for m, n in sizes:
        left, _ = Z(layers, N, m, n)
        if left:
            if m >= n:
                okR = False
            if m <= n:
                okL = False
            if not (okR or okL):
                return 'no'
    return 'CR' if (okR and okL) else ('R' if okR else 'L')


def census(N, D, M=5, verbose=True):
    seen, table, t0 = set(), {}, time.time()
    ntot = 0
    for first in (0, 1):
        pos = positions(N, D, first)
        for mask in range(1, 2 ** len(pos)):
            gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
            c = compact(gates, N)
            if c is None or c in seen:
                continue
            cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
            seen.add(c); seen.add(cm)
            # every wire of the unit cell must be touched by the lattice at least via the brickwork
            ntot += 1
            cls = classify(c, N, M)
            if cls == 'no':
                continue
            vel, perm = worldlines(c, N)
            rays, vE = elt_from_worldlines(vel, N)
            key = (cls, tuple((str(v), k) for v, k in rays))
            ent = table.setdefault(key, dict(count=0, example=c, vE=str(vE), ngates=sum(map(len, c))))
            ent['count'] += 1
            if sum(map(len, c)) < ent['ngates']:
                ent.update(example=c, ngates=sum(map(len, c)))
    if verbose:
        print("N=%d D=%d: %d distinct base gates (up to mirror), %.0fs" % (N, D, ntot, time.time() - t0))
    return table, ntot


if __name__ == "__main__":
    N, D = int(sys.argv[1]), int(sys.argv[2])
    M = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    table, ntot = census(N, D, M)
    rows = sorted(table.items(), key=lambda kv: (kv[0][0], len(kv[0][1]), kv[0][1]))
    for (cls, rays), ent in rows:
        print("  %-2s rays=%-55s v_E=%-5s  #=%-5d e.g. %s" % (cls, list(rays), ent['vE'], ent['count'], [list(l) for l in ent['example']]))
    json.dump([dict(cls=k[0], rays=k[1], **{a: (b if a != 'example' else [list(l) for l in b]) for a, b in v.items()})
               for k, v in rows], open('census_N%d_D%d.json' % (N, D), 'w'))
