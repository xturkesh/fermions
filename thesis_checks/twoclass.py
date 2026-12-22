"""
The two-class theorem (notes, Sec. 5): strands that are monotone in time, with the lower boundary
split in two arcs (state a on the left, b on the right) and the upper boundary split at a cut.

    If two strands that START on different lower arcs never meet more than once, the diagram is
    completely reducible, whatever the strands that start on the same arc do (and the same with
    "end on different upper arcs").

Proof in the notes: the crossings split into a set A, removed from the a side, and its complement,
removed from the b side; each of the two removal orders is acyclic.  This file checks
  (1) the theorem on random circuits;
  (2) the two ingredients of the proof on the same circuits: A contains no crossing of a strand that
      joins b to b, and both sweeps go through in the order used in the proof;
  (3) the resulting criterion for the diamonds Z(m,n) of the census of spacetime lattices.

usage: python twoclass.py random n maxgates trials [seed]
       python twoclass.py census N D [M]
"""
import sys, time, random
from reducibility import build, reduce, A, B
from census import positions, compact
from pairwise import circuit_table, strands_of


def random_two_class(n, p, ng, rng):
    """random circuit on n wires, the first p of class R and the others of class L at the bottom;
    a gate is refused if its inputs are (L, R): then an R and an L meet at most once"""
    cls = ['R'] * p + ['L'] * (n - p)
    gates = []; tries = 0
    while len(gates) < ng and tries < 40 * ng:
        tries += 1
        b = rng.randrange(n - 1)
        if cls[b] == 'L' and cls[b + 1] == 'R':
            continue
        cls[b], cls[b + 1] = cls[b + 1], cls[b]
        gates.append(b)
    return gates


def sweeps(n, p, gates, c):
    """the removal order of the proof.  Returns (ok, |A|, number of crossings, A meets a b-b strand?)"""
    # strands: start wire s -> list of (gate index, came from below as left/right)
    pos = list(range(n))                       # pos[w] = strand on wire w
    events = {s: [] for s in range(n)}         # crossings along each strand, in time order
    pair = []
    for g, b in enumerate(gates):
        x, y = pos[b], pos[b + 1]
        events[x].append(g); events[y].append(g)
        pair.append((x, y))
        pos[b], pos[b + 1] = y, x
    end = {s: w for w, s in enumerate(pos)}
    kind = {}
    for s in range(n):
        lo = 'R' if s < p else 'L'
        kind[s] = lo + ('a' if end[s] < c else 'b')
    ng = len(gates)
    # A = crossings on Ra strands + crossings that reach one of them going downstream along the
    # transversal strands (Rb upwards, La downwards)
    inA = [False] * ng
    stack = []
    for g, (x, y) in enumerate(pair):
        if kind[x] == 'Ra' or kind[y] == 'Ra':
            inA[g] = True; stack.append(g)
    while stack:
        g = stack.pop()
        for s in pair[g]:
            ev = events[s]; i = ev.index(g)
            if kind[s] == 'Rb':
                ups = ev[:i]                   # upstream = below
            elif kind[s] == 'La':
                ups = ev[i + 1:]               # upstream = above
            else:
                continue
            for h in ups:
                if not inA[h]:
                    inA[h] = True; stack.append(h)
    hits_bb = any(inA[g] and ('Lb' in (kind[pair[g][0]], kind[pair[g][1]])) for g in range(ng))
    # sweeps: a crossing is removed when everything upstream on both strands has been removed
    removed = [False] * ng
    def upstream(g, s, side):
        ev = events[s]; i = ev.index(g)
        if side == 'a':
            return ev[:i] if kind[s][0] == 'R' else ev[i + 1:]      # R: from below; La: from above
        return ev[i + 1:] if kind[s][0] == 'R' else ev[:i]          # Rb: from above; L: from below
    progress = True
    while progress:
        progress = False
        for g in range(ng):
            if removed[g]:
                continue
            side = 'a' if inA[g] else 'b'
            if all(removed[h] for s in pair[g] for h in upstream(g, s, side)):
                removed[g] = True; progress = True
    return all(removed), sum(inA), ng, hits_bb


def bottom_top_conditions(strs):
    """S_low: no two strands with different lower labels share two gates; S_up: the same with upper labels"""
    where = {}
    for i, (_, _, gates) in enumerate(strs):
        for g in gates:
            where.setdefault(g, []).append(i)
    cnt = {}
    for g, (i, j) in where.items():
        key = (i, j) if i < j else (j, i)
        cnt[key] = cnt.get(key, 0) + 1
    s_low = s_up = True
    for (i, j), k in cnt.items():
        if k >= 2:
            if strs[i][0] != strs[j][0]:
                s_low = False
            if strs[i][1] != strs[j][1]:
                s_up = False
    return s_low, s_up


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    if mode == "random":
        n, maxg, trials = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
        nred = nbad = nsweep = nbb = 0; multi = 0
        for _ in range(trials):
            p = rng.randint(0, n); c = rng.randint(0, n)
            gates = random_two_class(n, p, rng.randint(1, maxg), rng)
            nbr = circuit_table(n, gates, [A] * p + [B] * (n - p), [A] * c + [B] * (n - c))
            strs = strands_of(nbr)
            s_low, _ = bottom_top_conditions(strs)
            assert s_low
            left, _ = reduce(nbr)
            nred += left == 0; nbad += left != 0
            ok, na, ng, hits = sweeps(n, p, gates, c)
            nsweep += ok; nbb += hits
            # how often the circuit is NOT a pseudoline arrangement
            pos = list(range(n)); met = set(); rep = False
            for b in gates:
                key = (min(pos[b], pos[b + 1]), max(pos[b], pos[b + 1]))
                rep |= key in met; met.add(key); pos[b], pos[b + 1] = pos[b + 1], pos[b]
            multi += rep
        print("two-class circuits, n=%d, up to %d gates, %d trials (%d with repeated meetings): reducible %d, NOT reducible %d ; "
              "sweeps of the proof complete in %d ; A touches a b-b strand in %d   (%.0fs)"
              % (n, maxg, trials, multi, nred, nbad, nsweep, nbb, time.time() - t0))
    else:
        N, D = int(sys.argv[2]), int(sys.argv[3]); M = int(sys.argv[4]) if len(sys.argv) > 4 else 5
        seen = set(); ntot = ndiag = nred = viol = nexpl = 0
        lat_cr = lat_expl = lat_pseudo_like = 0
        for first in (0, 1):
            pos = positions(N, D, first)
            for mask in range(1, 2 ** len(pos)):
                gates = [pos[k] for k in range(len(pos)) if mask >> k & 1]
                c = compact(gates, N)
                if c is None or c in seen:
                    continue
                cm = tuple(tuple(sorted(2 * N - 2 - b for b in layer)) for layer in c)
                seen.add(c); seen.add(cm); ntot += 1
                all_red = all_expl = True
                for m in range(1, M + 1):
                    for n in range(1, M + 1):
                        nbr, _ = build(c, N, m, n)
                        s_low, s_up = bottom_top_conditions(strands_of(nbr))
                        left, _ = reduce(nbr)
                        ndiag += 1; red = left == 0; nred += red
                        if (s_low or s_up) and not red:
                            viol += 1
                        if red and (s_low or s_up):
                            nexpl += 1
                        all_red &= red; all_expl &= (s_low or s_up)
                lat_cr += all_red; lat_expl += all_expl
        print("census N=%d D=%d M=%d: %d base gates, %d diagrams, %d reducible, of which %d satisfy the two-class condition (from below or from above); "
              "diagrams satisfying it but NOT reducible: %d (must be 0)" % (N, D, M, ntot, ndiag, nred, nexpl, viol))
        print("    lattices completely reducible up to %dx%d: %d ; of these, with the two-class condition in every diagram: %d   (%.0fs)"
              % (M, M, lat_cr, lat_expl, time.time() - t0))
