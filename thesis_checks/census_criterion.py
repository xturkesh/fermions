"""
Census of completely reducible lattices from the exact criterion (notes, classification theorem):
a base gate gives a completely reducible lattice  <=>  two worldlines that meet more than once move
through the same base gates.  No diamond is reduced, so there is no finite-size cut-off, and the
result can be compared with the census obtained by explicit reduction (census_N*_D*.json).

usage: python census_criterion.py N D [processes]
"""
import sys, time, json
from multiprocessing import Pool
from census import positions, compact
from reducibility import worldlines, elt_from_worldlines
from classify_lattices import travel_together_criterion

N = D = None


def work(c):
    crit, worst, pseudo = travel_together_criterion(c, N)
    if not crit:
        return None
    vel, _ = worldlines([list(l) for l in c], N)
    rays, vE = elt_from_worldlines(vel, N)
    return tuple((str(v), k) for v, k in rays), pseudo


if __name__ == "__main__":
    N, D = int(sys.argv[1]), int(sys.argv[2]); nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    t0 = time.time(); seen = set(); forms = []
    for first in (0, 1):
        pos = positions(N, D, first)
        for mask in range(1, 2 ** len(pos)):
            gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
            c = compact(gates, N)
            if c is None or c in seen:
                continue
            cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
            seen.add(c); seen.add(cm); forms.append(c)
    print("N=%d D=%d: %d base gates enumerated (%.0fs)" % (N, D, len(forms), time.time() - t0), flush=True)
    if nproc > 1:
        with Pool(nproc) as pool:
            res = pool.map(work, forms, chunksize=500)
    else:
        res = [work(c) for c in forms]
    tab = {}; npseudo = 0
    for r in res:
        if r is None:
            continue
        tab[r[0]] = tab.get(r[0], 0) + 1; npseudo += r[1]
    ncr = sum(tab.values())
    # ray structures up to mirror image
    def mirror(rays):
        return tuple(sorted(((str(-__import__('fractions').Fraction(v)), k) for v, k in rays), key=lambda x: __import__('fractions').Fraction(x[0])))
    classes = set(min(r, mirror(r)) for r in tab)
    byrays = {}
    for r in classes:
        byrays[len(r)] = byrays.get(len(r), 0) + 1
    print("    completely reducible by the criterion: %d base gates (%d of them pseudoline), %d ray structures (%d up to mirror image); by number of rays: %s   (%.0fs)"
          % (ncr, npseudo, len(tab), len(classes), dict(sorted(byrays.items())), time.time() - t0))
    try:
        old = json.load(open("census_N%d_D%d.json" % (N, D)))
        oldtab = {tuple(tuple(x) for x in e["rays"]): e["count"] for e in old if e["cls"] == "CR"}
        same = oldtab == tab
        print("    census by explicit reduction: %d completely reducible base gates, %d ray structures -> %s"
              % (sum(oldtab.values()), len(oldtab), "IDENTICAL" if same else "DIFFERENT"))
        if not same:
            for r in sorted(set(oldtab) | set(tab)):
                if oldtab.get(r, 0) != tab.get(r, 0):
                    print("        %s : reduction %d, criterion %d" % (list(r), oldtab.get(r, 0), tab.get(r, 0)))
    except FileNotFoundError:
        pass
