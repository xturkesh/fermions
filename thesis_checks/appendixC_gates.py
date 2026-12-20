"""
Hierarchy conditions, version by version, for

  * the N = 2 base gates of thesis App. C.2, eqs. (C.11)-(C.14), built from random
    dual-unitary qubit gates (local dimension q = 4);
  * the published "sheared square lattice" gates, eqs. (83)-(84) of Rampp, Rather and
    Claeys, Phys. Rev. Research 6, 033271 (2024):  U_{ab,cd} = delta_ac H_ab H_bd / sqrt(q)
    with H a complex Hadamard matrix.

The thesis (Sec. 7.3.2) states that sheared dual-unitary gates satisfy the DU*3
condition (7.2) only for U and S U^T S.  That is what happens for (C.13); the gates
(83)-(84) and the base gate (C.11) satisfy all four versions.
"""
import numpy as np
import hierarchy as H
from lattice_gates import base_gate
from reducibility import worldlines, elt_from_worldlines


def report(name, U, q):
    SW = np.asarray(H.swap_gate(q)); v = H.versions(U, q)
    print("%-40s DU2 (I,II) %.0e %.0e | DU3 (I,II) %.0e %.0e | DU*3 (U,SUS,U^T,SU^TS) %s | rank %d" % (
        name, H.res_DUk_I(U, q, 2), H.res_DUk_I(SW @ U @ SW, q, 2), H.res_DUk_I(U, q, 3), H.res_DUk_I(SW @ U @ SW, q, 3),
        " ".join("%.0e" % H.res_DUstar3_I(v[n], q) for n in ("U", "SUS", "UT", "SUTS")), int((H.schmidt_values(U, q) > 1e-8).sum())))


def gate83(Hm):
    q = Hm.shape[0]; U = np.zeros((q, q, q, q), dtype=complex)
    for a in range(q):
        for b in range(q):
            for d in range(q):
                U[a, b, a, d] = Hm[a, b] * Hm[b, d] / np.sqrt(q)
    return U.reshape(q * q, q * q)


if __name__ == "__main__":
    rng = np.random.default_rng(7)
    for name, layers in (("(C.11) as drawn [[2],[1]]", [[2], [1]]), ("(C.11) translated [[1],[0]]", [[1], [0]]),
                         ("(C.12) Kagome [[1],[2],[1]]", [[1], [2], [1]]), ("(C.13) [[2],[1],[2],[1]]", [[2], [1], [2], [1]]),
                         ("(C.14) [[0],[1],[2],[1]]", [[0], [1], [2], [1]])):
        vel, _ = worldlines(layers, 2); rays, vE = elt_from_worldlines(vel, 2)
        report(name, base_gate(layers, 4, rng), 4)
        print("        worldline velocities:", [(str(a), b) for a, b in rays])
    print()
    report("RRC24 eq.(84), q=2", np.array([[1, 1, 0, 0], [1, -1, 0, 0], [0, 0, 1, 1], [0, 0, -1, 1]], dtype=complex) / np.sqrt(2), 2)
    for q in (3, 4, 5):
        F = np.exp(2j * np.pi * np.outer(np.arange(q), np.arange(q)) / q)
        D1, D2 = np.exp(1j * rng.uniform(0, 6, q)), np.exp(1j * rng.uniform(0, 6, q))
        report("RRC24 eq.(83), q=%d, dephased Fourier" % q, gate83(D1[:, None] * F * D2[None, :]), q)
