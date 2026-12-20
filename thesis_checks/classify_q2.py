"""
Classification of the two-qubit solutions found by search_hierarchy.py.

Every two-qubit gate of operator Schmidt rank 2 is (a x b) exp(-i J ZZ) (c x d).
In a brickwork circuit only three numbers survive the gauge freedom:

  J     in (0, pi/4]                 Schmidt values (2 cos J, 2 sin J); flat iff J = pi/4
  c_L = | n(a Z a^+) . n(d^+ Z d) |  dressing of the wire leaving a gate on its left leg
  c_R = | n(b Z b^+) . n(c^+ Z c) |  dressing of the wire leaving a gate on its right leg

where n(.) is the Bloch vector.  c = 1: the dressing is diagonal (or a bit flip
times diagonal); c = 0: the dressing is Hadamard-like (unbiased).

  CNOT class (DU2)        : J = pi/4, (c_L, c_R) = (0, 0)
  eq. (16) of the notes   : J = pi/4, (c_L, c_R) = (0, 1) or (1, 0)
  diagonal / (4.11) class : any J,    (c_L, c_R) = (1, 1)

usage: python classify_q2.py        (needs the search_*_q2_seed*.json files)
"""
import json, sys
import numpy as np
import hierarchy as H

PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
I2 = np.eye(2)
SW = np.asarray(H.swap_gate(2))


def axes(U, site):
    """Pauli transfer matrix of the one-site channel on `site`; returns (singular values, n_out, n_in)."""
    emb = (lambda s: np.kron(s, I2)) if site == 0 else (lambda s: np.kron(I2, s))
    R = np.array([[np.trace(emb(si) @ U @ emb(sj) @ U.conj().T).real / 4 for sj in PAULI] for si in PAULI])
    W, s, Vt = np.linalg.svd(R)
    return s, W[:, 0], Vt[0]


def invariants(U):
    sv = np.sort(H.schmidt_values(U, 2))[::-1]
    J = float(np.arctan2(sv[1], sv[0]))
    s1, o1, i1 = axes(U, 0)
    s2, o2, i2 = axes(U, 1)
    return J, abs(float(o1 @ i2)), abs(float(o2 @ i1))


def classify(U, tol=1e-8, rank_tol=1e-3):
    sv = np.sort(H.schmidt_values(U, 2))[::-1]
    rank = int((sv > rank_tol).sum())
    du = float(H.res_DU(U, 2))
    d2a = float(H.res_DUk_I(U, 2, 2)); d2b = float(H.res_DUk_I(SW @ U @ SW, 2, 2))
    if du < tol:
        kind = 'DU'
    elif max(d2a, d2b) < tol and rank > 1:
        kind = 'DU2'
    elif min(d2a, d2b) < tol and rank > 1:
        kind = 'DU2 one side'
    elif rank == 1:
        kind = 'product'
    elif rank == 2 and min(invariants(U)[1:]) > 1 - 1e-6:
        kind = 'diagonal class'              # (J; 1, 1): diagonal gates and eq. (4.11) of the thesis
    else:
        kind = 'other'
    return kind, rank, sv, (du, d2a, d2b)


def selftest():
    rng = np.random.default_rng(0)
    from qubit_fdu3 import gate, CZ, Rz, Ry
    from otoc_mcs import haar_u
    U = gate(*rng.uniform(0, 2 * np.pi, 2))
    assert np.allclose(invariants(U), (np.pi / 4, 0, 1), atol=1e-9), invariants(U)
    V = np.kron(haar_u(2, rng), haar_u(2, rng)) @ U @ np.kron(haar_u(2, rng), haar_u(2, rng))
    assert abs(invariants(V)[0] - np.pi / 4) < 1e-9                 # J is invariant under any local dressing
    g1, g2 = haar_u(2, rng), haar_u(2, rng)                         # brickwork gauge (g1 x g2) U (g2^+ x g1^+)
    G = np.kron(g1, g2) @ U @ np.kron(g2.conj().T, g1.conj().T)
    assert np.allclose(invariants(G), (np.pi / 4, 0, 1), atol=1e-9), invariants(G)
    cnot = np.kron(I2, Ry(np.pi / 2)) @ CZ @ np.kron(I2, Ry(-np.pi / 2))
    assert np.allclose(invariants(cnot), (np.pi / 4, 0, 0), atol=1e-9), invariants(cnot)
    print("self-test passed: eq. (16) -> (pi/4, 0, 1), CNOT -> (pi/4, 0, 0); gauge invariance holds")


if __name__ == "__main__":
    selftest()
    files = [("FDU3", "search_FDU3_q2_seed11.json"), ("DU*3", "search_DUs3_q2_seed12.json"), ("DU3", "search_DU3_q2_seed13.json")]
    out = {}
    for cond, fn in files:
        try:
            sols = json.load(open(fn))["sols"]
        except FileNotFoundError:
            print("missing", fn, "- run search_hierarchy.py first"); continue
        groups = {}
        margins = []
        for s in sols:
            U = np.array(s["U_re"]) + 1j * np.array(s["U_im"])
            kind, rank, sv, (du, d2a, d2b) = classify(U)
            margins += [du, d2a, d2b]
            rec = dict(sv=sv, loss=s["loss"])
            if kind in ('DU2', 'DU2 one side', 'diagonal class', 'other'):
                rec["inv"] = invariants(U)
            if cond != "DU3":
                rec["dus4"] = sum(H.res_DUstark(U, 2, 4).values())
            groups.setdefault(kind, []).append(rec)
        m = np.array(margins)
        print("\n=== condition %s: %d converged starts (max loss %.1e)" % (cond, len(sols), max(s["loss"] for s in sols)))
        print("    residuals used for the classification: largest value counted as zero %.1e, smallest counted as non-zero %.1e"
              % (m[m < 1e-8].max(), m[m >= 1e-8].min()))
        out[cond] = {}
        for kind in ('DU', 'DU2', 'DU2 one side', 'product', 'diagonal class', 'other'):
            g = groups.get(kind, [])
            line = "  %-13s %5d" % (kind, len(g))
            out[cond][kind] = len(g)
            if g and "inv" in g[0]:
                inv = np.array([r["inv"] for r in g])
                line += " | J/(pi/4) in [%.6f, %.6f]" % (inv[:, 0].min() / (np.pi / 4), inv[:, 0].max() / (np.pi / 4))
                pairs = np.sort(inv[:, 1:], axis=1)
                line += " | min(c_L,c_R) in [%.2e, %.6f], max(c_L,c_R) in [%.6f, %.6f]" % (
                    pairs[:, 0].min(), pairs[:, 0].max(), pairs[:, 1].min(), pairs[:, 1].max())
                if kind == 'diagonal class':
                    sv2 = np.array([r["sv"][1] for r in g])
                    line += "\n" + " " * 22 + "second Schmidt value in [%.1e, %.3f]; of these %d below 1e-2" % (sv2.min(), sv2.max(), int((sv2 < 1e-2).sum()))
            if g and "dus4" in g[0]:
                d4 = np.array([r["dus4"] for r in g])
                line += " | DU*4 residual in [%.1e, %.1e]" % (d4.min(), d4.max())
            print(line)
    json.dump(out, open("classify_q2.json", "w"), indent=1)
