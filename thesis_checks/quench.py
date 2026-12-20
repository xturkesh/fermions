"""
Quenches from Bell-pair product states in spacetime lattices of dual-unitary gates.

Ring of S q-sites (S even), each made of N d-qudit wires; t layers of the brickwork of base
gates; initial state = Bell pairs on wires (w, w+1) with w = offset mod 2.  In the replicated
(folded) network a Bell pair is a "cup" joining the two wires, so the same boundary-reduction
algorithm of reducibility.py applies: the top boundary carries the permutation state 'b' on
the subsystem A and 'a' elsewhere.  If every gate is removed,
        S_A^(alpha) = N_ab log d      for every Renyi index alpha,
with N_ab the number of open strands joining an 'a' end to a 'b' end.
"""
import numpy as np
from reducibility import A, B, reduce


def build_quench(layers, N, S, t, colors, offset=0, pairs=None):
    """colors: list of A/B codes for the S*N output wires; pairs: list of Bell pairs (w, w') covering
    all wires (default: nearest neighbours (w, w+1), w = offset mod 2). Returns (nbr, nab0)."""
    W = S * N
    nbr = []
    ends = [None] * W                       # current upper end of each wire (None = still at the bottom)
    bottom = [None] * W                     # what is attached to the bottom of the wire
    for tau in range(t):
        for s in range(tau % 2, S, 2):
            off = s * N
            for layer in layers:
                for b in layer:
                    g = len(nbr) // 4
                    nbr.extend([None] * 4)
                    for p, w in ((0, (off + b) % W), (1, (off + b + 1) % W)):
                        e = ends[w]
                        if e is None:
                            bottom[w] = 4 * g + p
                        else:
                            nbr[4 * g + p] = e; nbr[e] = 4 * g + p
                        ends[w] = 4 * g + 2 + p
    nab0 = 0
    for w in range(W):
        if ends[w] is None:
            bottom[w] = colors[w]           # no gate on this wire: the cup sees the top state directly
        else:
            nbr[ends[w]] = colors[w]
    if pairs is None:
        pairs = [(w % W, (w + 1) % W) for w in range(offset, W + offset, 2)]
    for w1, w2 in pairs:                    # cups
        x, y = bottom[w1], bottom[w2]
        if x >= 0 and y >= 0:
            nbr[x] = y; nbr[y] = x
        elif x >= 0:
            nbr[x] = y
        elif y >= 0:
            nbr[y] = x
        elif x != y:
            nab0 += 1
    return nbr, nab0


def block_entropy(layers, N, S, t, ell, offset=0, start=0, pairs=None):
    """(unreduced gates, N_ab) for a block of ell consecutive wires starting at wire `start`"""
    W = S * N
    colors = [A] * W
    for k in range(ell):
        colors[(start + k) % W] = B
    return reduce(*build_quench(layers, N, S, t, colors, offset, pairs))


# ------------------------------------------------------------------ brute force (qubits)
def brute_force(layers, N, S, t, ell, rng, offset=0, start=0):
    """Renyi-2 and von Neumann entropy (in units of log 2) with random dual-unitary qubit gates"""
    from otoc_mcs import du_gate
    W = S * N
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    psi = np.array([1.0 + 0j])
    for _ in range(W // 2):
        psi = np.kron(psi, bell)
    psi = psi.reshape((2,) * W)
    if offset % 2:                                         # pairs (1,2),(3,4),...,(W-1,0)
        psi = np.moveaxis(psi, 0, -1)
    for tau in range(t):
        for s in range(tau % 2, S, 2):
            for layer in layers:
                for b in layer:
                    i, j = (s * N + b) % W, (s * N + b + 1) % W
                    g = du_gate(rng.uniform(0.1, 0.7), rng).reshape(2, 2, 2, 2)
                    psi = np.moveaxis(np.tensordot(g, psi, axes=([2, 3], [i, j])), (0, 1), (i, j))
    idx = [(start + k) % W for k in range(ell)]
    rest = [w for w in range(W) if w not in idx]
    M = psi.transpose(idx + rest).reshape(2 ** ell, -1)
    p = np.linalg.svd(M, compute_uv=False) ** 2
    p = p[p > 1e-14]
    return -np.log2((p ** 2).sum()), -(p * np.log2(p)).sum()


if __name__ == "__main__":
    from reducibility import EXAMPLES, worldlines, elt_from_worldlines
    rng = np.random.default_rng(2)
    extra = {'sheared (C.11)': (2, [[1], [0]]), '4-ray asym.': (4, [[0, 2, 4, 6], [1, 3], [2, 4], [1, 3, 5]])}
    lat = dict(EXAMPLES); lat.update(extra)

    print("1) brute-force check with random DU qubit gates (ring of 16 qubits): S_2 and S_vN in units of log 2")
    for name, S, tmax in (('DU brickwork (6.3)', 16, 3), ('Kagome (6.4)', 8, 3), ('sheared (C.11)', 8, 3), ('4-pyramid (6.5)', 4, 2)):
        N, layers = lat[name]
        for offset in (0, 1):
            for t in range(1, tmax + 1):
                for ell in (3, 6, 8):
                    left, nab = block_entropy(layers, N, S, t, ell, offset)
                    s2, s1 = brute_force(layers, N, S, t, ell, rng, offset)
                    tag = "reducible:  N_ab = %d" % nab if left == 0 else "NOT reducible (%d gates left)" % left
                    ok = "" if left else ("  OK" if abs(s2 - nab) < 1e-9 and abs(s1 - nab) < 1e-9 else "  MISMATCH")
                    print("   %-20s offset %d t=%d ell=%d : %-34s brute force S_2 = %.6f  S_vN = %.6f%s" % (name, offset, t, ell, tag, s2, s1, ok))
