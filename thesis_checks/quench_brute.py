"""
Brute-force check of the criterion for solvable Bell-pair quenches (notes, theorem on solvable
states): exact entanglement entropies with random dual-unitary qubit gates on a ring of 16-18
qubits, for EVERY periodic Bell pairing (also not nearest-neighbour) and every position of the
two cuts.  Claim: S_2 = S_vN = N_ab log 2 for all cut positions  <=>  the criterion holds
(no left member of a pair has met a right member that started on its right).

Times are limited to those for which the light cones of the two cuts do not overlap.
usage: python quench_brute.py
"""
import time
import numpy as np
from otoc_mcs import du_gate
from reducibility import reduce, A, B
from quench import build_quench
from quench_scan import matchings
from quench_theorem import violation_times


def entropies(layers, N, S, t, pairs, block, rng):
    W = S * N
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    psi = np.array([1.0 + 0j]); order = []
    for a, b in pairs:
        psi = np.kron(psi, bell); order += [a, b]
    psi = psi.reshape((2,) * W).transpose(np.argsort(order))          # axis w = wire w
    for tau in range(t):
        for s in range(tau % 2, S, 2):
            for layer in layers:
                for b in layer:
                    i, j = (s * N + b) % W, (s * N + b + 1) % W
                    g = du_gate(rng.uniform(0.1, 0.7), rng).reshape(2, 2, 2, 2)
                    psi = np.moveaxis(np.tensordot(g, psi, axes=([2, 3], [i, j])), (0, 1), (i, j))
    rest = [w for w in range(W) if w not in block]
    p = np.linalg.svd(psi.transpose(list(block) + rest).reshape(2 ** len(block), -1), compute_uv=False) ** 2
    p = p[p > 1e-14]
    return -np.log2((p ** 2).sum()), -(p * np.log2(p)).sum()


if __name__ == "__main__":
    rng = np.random.default_rng(11)
    # (name, N, base gate, ring size in q-sites, largest time, keep one state in `every`)
    cases = [("DU brickwork", 1, [[0]], 16, 3, 1), ("Kagome", 2, [[0, 2], [1]], 8, 1, 1), ("sheared (C.11)", 2, [[1], [0]], 8, 1, 1),
             ("3-ray {-1,0,1/3}", 3, [[0, 2], [1], [0]], 6, 1, 1), ("3-ray {-1,-1/3,1}", 3, [[0, 2], [1, 3], [0, 2, 4]], 6, 1, 1)]
    for name, N, layers, S, tmax, every in cases:
        W = S * N; t0 = time.time(); nstate = nagree = nsolv = 0; worst_int = 0.0; smallest_gap = 9.0; count = 0
        for shift in range(2 * N):
            for m in matchings(list(range(2 * N))):
                count += 1
                if count % every:
                    continue
                pairs = [((c * 2 * N + shift + a) % W, (c * 2 * N + shift + b) % W) for c in range(S // 2) for a, b in m]
                for t in range(1, tmax + 1):
                    crit = violation_times(layers, N, S, t, pairs) is None
                    exact = True; dev = 0.0
                    for start in range(0, 2 * N):                      # all inequivalent positions of the two cuts
                        block = [(start + k) % W for k in range(W // 2)]
                        colors = [B if w in block else A for w in range(W)]
                        left, nab = reduce(*build_quench(layers, N, S, t, colors, pairs=pairs))
                        s2, s1 = entropies(layers, N, S, t, pairs, block, rng)
                        d = max(abs(s2 - nab), abs(s1 - nab))
                        dev = max(dev, d)
                        if d > 1e-8:
                            exact = False
                    nstate += 1; nsolv += crit; nagree += (crit == exact)
                    if crit:
                        worst_int = max(worst_int, dev)
                    else:
                        smallest_gap = min(smallest_gap, dev)
        print("%-18s ring of %2d qubits, t <= %d: %4d (state, time) cases, criterion satisfied in %3d; entropies exact iff criterion: %d/%d ; "
              "max |S - N_ab| when satisfied %.1e, min over violating cases of the largest deviation %.2e   (%.0fs)"
              % (name, W, tmax, nstate, nsolv, nagree, nstate, worst_int, smallest_gap, time.time() - t0), flush=True)
