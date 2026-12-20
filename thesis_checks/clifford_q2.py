"""
Exhaustive check of the hierarchy conditions on the two-qubit Clifford group
(11520 gates modulo phase).

Purpose: an independent test of hierarchy.py against published numbers.
Rampp, Rather and Claeys (arXiv:2606.23803, App. on Clifford gates) report
    10944 gates satisfying at least one of the two DU2 conditions,
     8640 gates satisfying both,
      576 gates satisfying neither, all of which satisfy DU3 and none DU*3.
The script reproduces these counts and then asks the question that search
leaves out: what about the 10944 - 8640 = 2304 gates that satisfy exactly one
DU2 condition?
"""
import numpy as np
import hierarchy as H
from classify_q2 import invariants

I2 = np.eye(2)
Hd = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
Sg = np.diag([1, 1j])
CZ = np.diag([1, 1, 1, -1]).astype(complex)
GENS = [np.kron(Hd, I2), np.kron(I2, Hd), np.kron(Sg, I2), np.kron(I2, Sg), CZ]
SW = np.asarray(H.swap_gate(2))
TOL = 1e-10


def key(U):
    """canonical form modulo global phase"""
    flat = U.ravel()
    k = np.argmax(np.abs(flat) > 1e-9)
    V = U * (abs(flat[k]) / flat[k])
    return tuple(np.round(V.ravel(), 6).view(float).round(6) + 0.0)


def clifford_group():
    start = np.eye(4, dtype=complex)
    seen = {key(start): start}
    frontier = [start]
    while frontier:
        new = []
        for U in frontier:
            for g in GENS:
                V = g @ U
                k = key(V)
                if k not in seen:
                    seen[k] = V; new.append(V)
        frontier = new
    return list(seen.values())


if __name__ == "__main__":
    G = clifford_group()
    print("two-qubit Clifford gates modulo phase:", len(G))
    rows = []
    for U in G:
        d2 = (float(H.res_DUk_I(U, 2, 2)) < TOL, float(H.res_DUk_I(SW @ U @ SW, 2, 2)) < TOL)
        d3 = (float(H.res_DUk_I(U, 2, 3)) < TOL, float(H.res_DUk_I(SW @ U @ SW, 2, 3)) < TOL)
        ds = tuple(float(H.res_DUstar3_I(V, 2)) < TOL for V in H.versions(U, 2).values())
        du = float(H.res_DU(U, 2)) < TOL
        rank = int((H.schmidt_values(U, 2) > 1e-6).sum())
        rows.append((d2, d3, ds, du, rank, U))
    n1 = sum(any(r[0]) for r in rows); n2 = sum(all(r[0]) for r in rows); n0 = len(rows) - n1
    print("satisfy at least one DU2 condition: %d   (published: 10944)" % n1)
    print("satisfy both DU2 conditions:        %d   (published: 8640)" % n2)
    print("satisfy neither:                    %d   (published: 576)" % n0)
    none = [r for r in rows if not any(r[0])]
    print("   of these: both DU3 conditions %d, all four DU*3 conditions %d, at least one DU*3 condition %d   (published: 576, 0)"
          % (sum(all(r[1]) for r in none), sum(all(r[2]) for r in none), sum(any(r[2]) for r in none)))
    both = [r for r in rows if all(r[0])]
    print("gates with both DU2 conditions: all four DU*3 conditions hold for %d of %d  (DU2 => DU*3);  DU %d, product %d, rank-2 %d"
          % (sum(all(r[2]) for r in both), len(both), sum(r[3] for r in both), sum(r[4] == 1 for r in both),
             sum((r[4] == 2) for r in both)))
    one = [r for r in rows if any(r[0]) and not all(r[0])]
    print("\ngates with exactly one DU2 condition: %d" % len(one))
    print("   both DU3 conditions: %d;  all four DU*3 conditions: %d;  Schmidt ranks: %s"
          % (sum(all(r[1]) for r in one), sum(all(r[2]) for r in one), sorted(set(r[4] for r in one))))
    inv = np.array([invariants(r[5]) for r in one])
    print("   invariants: J/(pi/4) in [%.6f, %.6f], min(c_L,c_R) max %.1e, max(c_L,c_R) min %.6f"
          % (inv[:, 0].min() / (np.pi / 4), inv[:, 0].max() / (np.pi / 4), np.sort(inv[:, 1:], axis=1)[:, 0].max(), np.sort(inv[:, 1:], axis=1)[:, 1].min()))
    d4 = [sum(H.res_DUstark(r[5], 2, 4).values()) for r in one[:200]]
    print("   DU*4 residual (first 200): min %.2f max %.2f" % (min(d4), max(d4)))
    ex = np.kron(Hd, I2) @ CZ
    print("\nexample (H x 1) CZ:  DU2 conditions %s, DU3 %s, DU*3 (U, SUS, U^T, SU^TS) %s"
          % ([float(H.res_DUk_I(ex, 2, 2)), float(H.res_DUk_I(SW @ ex @ SW, 2, 2))],
             [float(H.res_DUk_I(ex, 2, 3)), float(H.res_DUk_I(SW @ ex @ SW, 2, 3))],
             [float(H.res_DUstar3_I(V, 2)) for V in H.versions(ex, 2).values()]))
