"""
A qubit gate satisfying the full FDU3 conditions (DU3 x2 and DU*3 x4) that is
neither dual unitary nor DU2:

      U = (u_H x u_D) CZ ,   u_H = Rz(pa) Ry(pi/2)  (Hadamard-like),  u_D = Rz(pb) (diagonal)

Physical check: operator entanglement of the brickwork time-evolution operator
across all space-time cuts, and support of the two-point functions.
"""
import numpy as np
import hierarchy as H
from otoc_mcs import X, Y, Z, I2, expm_h, haar_u

CZ = np.diag([1, 1, 1, -1]).astype(complex)
Rz = lambda a: expm_h(Z, -a / 2)
Ry = lambda b: expm_h(Y, -b / 2)


def gate(pa, pb, ba=np.pi / 2, bb=0.0):
    return np.kron(Rz(pa) @ Ry(ba), Rz(pb) @ Ry(bb)) @ CZ


def apply2(M, g, i, L):
    """apply two-qubit gate g on qubits (i,i+1) to the row space of M (shape (2^L, anything))"""
    sh = M.shape
    M = M.reshape((2,) * L + (-1,))
    M = np.moveaxis(M, (i, i + 1), (0, 1))
    s2 = M.shape
    M = (g @ M.reshape(4, -1)).reshape(s2)
    return np.moveaxis(M, (0, 1), (i, i + 1)).reshape(sh)


def brickwork(g, L, t):
    """t layers; layer s acts on bonds (i,i+1) with i = s mod 2, open boundaries"""
    Ut = np.eye(2 ** L, dtype=complex)
    for s in range(t):
        for i in range(s % 2, L - 1, 2):
            Ut = apply2(Ut, g, i, L)
    return Ut


def op_purity(Ut, L, cut_in, cut_out):
    """purity of the Choi state for A = inputs[:cut_in] + outputs[:cut_out]"""
    T = Ut.reshape((2,) * (2 * L))                # outputs 0..L-1, inputs L..2L-1
    A = list(range(cut_out)) + [L + j for j in range(cut_in)]
    B = [k for k in range(2 * L) if k not in A]
    M = T.transpose(A + B).reshape(2 ** len(A), -1) / 2 ** (L / 2)
    s = np.linalg.svd(M, compute_uv=False) ** 2
    return (s ** 2).sum(), s


if __name__ == "__main__":
    rng = np.random.default_rng(5)
    np.set_printoptions(precision=3, suppress=True, linewidth=170)
    pa, pb = rng.uniform(0, 2 * np.pi, 2)
    U = gate(pa, pb)
    r = H.report(U, 2)
    v = H.versions(U, 2)
    print("gate (u_H x u_D) CZ with pa=%.3f pb=%.3f" % (pa, pb))
    print("  DU %.2e | DU2-I: U %.2e, SUS %.2e | DU3 %.2e | DU*3 (4 versions) %.2e | Schmidt %s"
          % (r['DU'], H.res_DUk_I(v['U'], 2, 2), H.res_DUk_I(v['SUS'], 2, 2), r['DU3'], r['DUs3'], r['schmidt']))
    L, c = 12, 6
    for name, g in (("FDU3 qubit gate", U), ("same local class, generic dressing", np.kron(haar_u(2, rng), haar_u(2, rng)) @ CZ)):
        print("\n%s: S_2(x,t)/log 2 of the brickwork evolution operator, cut from input bond %d to output bond %d+x" % (name, c, c))
        print("   t | " + " ".join("x=%+d " % x for x in range(-5, 6)))
        for t in range(1, 7):
            Ut = brickwork(g, L, t)
            row = []
            for x in range(-5, 6):
                p, s = op_purity(Ut, L, c, c + x)
                flat = np.ptp(s[s > 1e-12]) < 1e-9
                row.append("%5.2f%s" % (-np.log2(p), " " if flat else "*"))
            print("  %2d | " % t + " ".join(row))
        print("   (* = entanglement spectrum not flat)")
    # prediction for a completely reducible lattice with rays v=-1 (mult. 1/4) and v=+1/3 (mult. 3/4)
    # or its mirror image:  E(v) = sum_i n_i |v - v_i| / (2N)
    print("\ntwo-point functions <Z_0(t) O_x> for the FDU3 gate (max over O in {X,Y,Z}), L=12, site 0 = qubit 6")
    for t in range(1, 7):
        Ut = brickwork(U, L, t)
        row = []
        for x in range(-5, 6):
            best = 0
            for src in (X, Y, Z):
                A = np.kron(np.kron(np.eye(2 ** 6), src), np.eye(2 ** 5))
                At = Ut @ A @ Ut.conj().T
                for O in (X, Y, Z):
                    B = np.kron(np.kron(np.eye(2 ** (6 + x)), O), np.eye(2 ** (5 - x)))
                    best = max(best, abs(np.einsum('ij,ji->', At, B)) / 2 ** L)
            row.append("%6.3f" % best)
        print("  t=%d | " % t + " ".join(row))
