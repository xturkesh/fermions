"""
Chapter 6: complete reducibility of spacetime lattices of dual-unitary gates.

A base gate is a circuit of two-site DU gates on 2N wires, given as a list of
layers (bottom first), each layer a list of bonds i (gate on wires i,i+1).
Z(m,n) is the m x n diamond of base gates with boundary state 'a' on the two
left edges and 'b' on the two right edges.  A DU gate can be removed when two
*adjacent* legs (both inputs, both outputs, both left, both right) carry the
same boundary state; the state is then passed on to the other two legs.
The diagram is completely reducible iff every gate can be removed, and then
Z_alpha = d^{-(alpha-1) N_ab}, N_ab = number of wires joining 'a' to 'b'.
"""
from fractions import Fraction
from functools import lru_cache

A, B = -1, -2          # boundary states; ports: 0=inL 1=inR 2=outL 3=outR
PAIRS = ((0, 1, 2, 3), (2, 3, 0, 1), (0, 2, 1, 3), (1, 3, 0, 2))


def build(layers, N, m, n):
    """returns (nbr, nab0): nbr[4*g+p] = boundary code or 4*g'+p'"""
    nbr = []
    nab0 = 0
    outL, outR = {}, {}
    for s in range(2, m + n + 1):                 # s = i + j : base-layer time
        for i in range(max(1, s - n), min(m, s - 1) + 1):
            j = s - i
            ends = (outR[(i - 1, j)] if i > 1 else [A] * N) + (outL[(i, j - 1)] if j > 1 else [B] * N)
            ends = list(ends)
            for layer in layers:
                for b in layer:
                    g = len(nbr) // 4
                    nbr.extend([None] * 4)
                    for p, w in ((0, b), (1, b + 1)):
                        e = ends[w]
                        nbr[4 * g + p] = e
                        if e >= 0:
                            nbr[e] = 4 * g + p
                    ends[b], ends[b + 1] = 4 * g + 2, 4 * g + 3
            outL[(i, j)], outR[(i, j)] = ends[:N], ends[N:]
    for (i, j), ends in outL.items():
        if j == n:
            for e in ends:
                if e >= 0:
                    nbr[e] = A
                elif e == B:
                    nab0 += 1
    for (i, j), ends in outR.items():
        if i == m:
            for e in ends:
                if e >= 0:
                    nbr[e] = B
                elif e == A:
                    nab0 += 1
    return nbr, nab0


def reduce(nbr, nab0=0):
    """greedy removal; returns (number of gates left, N_ab)"""
    ng = len(nbr) // 4
    alive = [True] * ng
    nab = nab0
    stack = list(range(ng))
    left = ng
    while stack:
        g = stack.pop()
        if not alive[g]:
            continue
        base = 4 * g
        for p1, p2, p3, p4 in PAIRS:
            s = nbr[base + p1]
            if s < 0 and nbr[base + p2] == s:
                alive[g] = False
                left -= 1
                for p in (p3, p4):
                    e = nbr[base + p]
                    if e >= 0:
                        nbr[e] = s
                        stack.append(e // 4)
                    elif e != s:
                        nab += 1
                break
    return left, nab


def Z(layers, N, m, n):
    nbr, nab0 = build(layers, N, m, n)
    return reduce(nbr, nab0)


def mirror(layers, N):
    return [[2 * N - 2 - b for b in layer] for layer in layers]


def worldlines(layers, N):
    """velocities (in q-sites per base layer) of the 2N SWAP-circuit worldlines"""
    pos_out = list(range(2 * N))                    # perm[w_in] = w_out
    where = list(range(2 * N))                      # where[w] = input label currently on wire w
    for layer in layers:
        for b in layer:
            where[b], where[b + 1] = where[b + 1], where[b]
    perm = [0] * (2 * N)
    for w, lab in enumerate(where):
        perm[lab] = w
    # brickwork: a wire at local position w (0..2N-1) of a gate at q-site s exits at local position perm[w];
    # exit position p < N -> left q-site s (next gate at s-1, local p+N); p >= N -> q-site s+1 (next gate at s, local p-N)
    vel = []
    for w0 in range(2 * N):
        w, x, t, seen = w0, 0, 0, {}
        while (w not in seen):
            seen[w] = (x, t)
            p = perm[w]
            if p < N:
                x, w = x - 1, p + N
            else:
                x, w = x + 1, p - N
            t += 1
        x0, t0 = seen[w]
        vel.append(Fraction(x - x0, t - t0))
    return vel, perm


def elt_from_worldlines(vel, N):
    """E(v) = sum_i |v - v_i| / (2N)  (eq. 6.29); returns sorted (v_i, multiplicity) and v_E"""
    mult = {}
    for v in vel:
        mult[v] = mult.get(v, 0) + 1
    rays = sorted(mult.items())
    vE = sum(abs(v) * k for v, k in rays) / (2 * N)
    return rays, vE


def nab_swap(vel, N, m, n):
    """asymptotic crossing count predicted by (6.29): N * t * E(v) with t=m+n, v=(m-n)/(m+n)"""
    return sum(abs(Fraction(m - n) - v * (m + n)) for v in vel) / 2


def classify(layers, N, M=5):
    """'CR' if every Z(m,n), m,n<=M is reducible; 'R'/'L' if only for m>=n / m<=n; else 'no'"""
    okR = okL = True
    for m in range(1, M + 1):
        for n in range(1, M + 1):
            left, _ = Z(layers, N, m, n)
            if left:
                if m >= n:
                    okR = False
                if m <= n:
                    okL = False
                if not (okR or okL):
                    return 'no'
    return 'CR' if (okR and okL) else ('R' if okR else 'L')


EXAMPLES = {
    'DU brickwork (6.3)': (1, [[0]]),
    'Kagome (6.4)': (2, [[0, 2], [1]]),
    '3-pyramid (6.12)': (3, [[0, 2, 4], [1, 3], [2]]),
    'unsolvable (6.14)': (2, [[1], [0, 2], [1], [0, 2], [1]]),
    '4-pyramid (6.5)': (4, [[0, 2, 4, 6], [1, 3, 5], [2, 4], [3]]),
    '4-rocket (6.9)': (4, [[1, 5], [2, 4], [1, 3, 5], [2, 4], [3]]),
    '5-ray (6.10)': (5, [[0, 2, 6, 8], [1, 3, 5, 7], [2, 4, 6], [3, 5], [4]]),
}

if __name__ == "__main__":
    for name, (N, layers) in EXAMPLES.items():
        vel, perm = worldlines(layers, N)
        rays, vE = elt_from_worldlines(vel, N)
        cls = classify(layers, N, 6)
        # compare reduction count with worldline prediction on a few large diagrams
        chk = []
        for (m, n) in ((6, 6), (9, 3), (3, 9), (8, 5)):
            left, nab = Z(layers, N, m, n)
            chk.append("Z(%d,%d): left=%d N_ab=%d (6.29: %s)" % (m, n, left, nab, nab_swap(vel, N, m, n)))
        print("%-20s N=%d class=%-3s rays=%s v_E=%s" % (name, N, cls, [(str(v), k) for v, k in rays], vE))
        print("      " + " | ".join(chk))
