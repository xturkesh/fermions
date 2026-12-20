"""
Chapter 3: Hayden-Preskill recovery in *free-fermion* brickwork circuits
(Trotterised XX chain, gate exp(-i J (XX+YY)), open boundaries), at system
sizes far beyond the L=12 exact numerics of the thesis.

For a number-conserving Gaussian unitary with single-particle propagator u(t)
the Choi state is a Slater determinant and everything reduces to the singular
values s_k of the block u_{C,A} (amplitude to go from the input region A to
the output region C = complement of D):

    1 + delta      = prod_k (1 + s_k^2)^2                    (Renyi-2 decoding error)
    I(A':C)        = 2 sum_k [ ln2 - H2((1+s_k)/2) ]         (von Neumann)
    quasiparticle  = 2 ln2 * tr(u_CA^+ u_CA)                 (conjecture (3.52))

The script checks the formulas against a brute-force spin computation and then
studies the scaling limit.
"""
import numpy as np


def propagator(L, J, t):
    """single-particle unitary after t brickwork layers of exp(-iJ(XX+YY)) = exp(-2iJ(c^+c + h.c.))"""
    c, s = np.cos(2 * J), -1j * np.sin(2 * J)
    u = np.eye(L, dtype=complex)
    for layer in range(t):
        for i in range(layer % 2, L - 1, 2):
            a, b = u[i].copy(), u[i + 1].copy()
            u[i], u[i + 1] = c * a + s * b, s * a + c * b
    return u


def step(u, layer, J):
    L = u.shape[0]
    c, s = np.cos(2 * J), -1j * np.sin(2 * J)
    i = np.arange(layer % 2, L - 1, 2)
    a, b = u[i].copy(), u[i + 1].copy()
    u[i], u[i + 1] = c * a + s * b, s * a + c * b
    return u


def H2(x):
    x = np.clip(x, 1e-300, 1 - 1e-16)
    return -x * np.log(x) - (1 - x) * np.log1p(-x)


def hp_quantities(u, LA, LD):
    L = u.shape[0]
    s = np.linalg.svd(u[:L - LD, :LA], compute_uv=False)
    s = np.clip(s, 0, 1)
    log1pdelta = 2 * np.log1p(s ** 2).sum()
    I = 2 * (np.log(2) - H2((1 + s) / 2)).sum()
    qp = 2 * np.log(2) * (s ** 2).sum()
    return log1pdelta, I, qp, s


def brute_force(L, J, t, LA, LD):
    """spin-chain check: delta = dA dC tr[rho_{A'C}^2] - 1 from the full 2^L x 2^L evolution operator"""
    X = np.array([[0, 1], [1, 0]], dtype=complex); Y = np.array([[0, -1j], [1j, 0]])
    h = np.kron(X, X) + np.kron(Y, Y)
    w, v = np.linalg.eigh(h)
    g = (v * np.exp(-1j * J * w)) @ v.conj().T
    U = np.eye(2 ** L, dtype=complex)
    for layer in range(t):
        for i in range(layer % 2, L - 1, 2):
            T = U.reshape((2,) * L + (-1,))
            T = np.moveaxis(T, (i, i + 1), (0, 1)); sh = T.shape
            T = (g @ T.reshape(4, -1)).reshape(sh)
            U = np.moveaxis(T, (0, 1), (i, i + 1)).reshape(2 ** L, 2 ** L)
    T = U.reshape((2,) * (2 * L))                               # outputs 0..L-1, inputs L..2L-1
    Aset = list(range(L - LD)) + [L + j for j in range(LA)]     # C (outputs) + A' (inputs)
    rest = [k for k in range(2 * L) if k not in Aset]
    M = T.transpose(Aset + rest).reshape(2 ** len(Aset), -1) / 2 ** (L / 2)
    p = np.linalg.svd(M, compute_uv=False) ** 2
    S = -(p[p > 1e-15] * np.log(p[p > 1e-15])).sum()
    return 2 ** len(Aset) * (p ** 2).sum() - 1, (LA + L - LD) * np.log(2) - S     # delta, I(A':C)


if __name__ == "__main__":
    J = np.pi / 5
    print("1) check against brute force (L=10, J=pi/5)")
    for (t, LA, LD) in ((3, 1, 2), (9, 1, 3), (14, 2, 3), (25, 2, 5), (40, 3, 4)):
        l1, I, qp, s = hp_quantities(propagator(10, J, t), LA, LD)
        d, Ib = brute_force(10, J, t, LA, LD)
        print("   t=%2d LA=%d LD=%d : delta free-fermion %.10f  brute force %.10f | I(A:C) %.10f vs %.10f"
              % (t, LA, LD, np.expm1(l1), d, I, Ib))

    print("\n2) late-time plateau for LA=1: delta = (1-P_D)(3-P_D), P_D -> LD/L : no scrambling")
    for L in (12, 100, 1000):
        for frac in (0.25, 0.5, 0.75):
            LD = int(frac * L); u = propagator(L, J, 0); acc = []
            for t in range(6 * L):
                u = step(u, t, J)
                if t > 4 * L:
                    acc.append(np.expm1(hp_quantities(u, 1, LD)[0]))
            print("   L=%4d LD/L=%.2f : time-averaged delta = %.4f   prediction (1-f)(3-f) = %.4f"
                  % (L, frac, np.mean(acc), (1 - frac) * (3 - frac)))

    print("\n3) scaling limit (LA = L/8, LD = L/4, t = 0.9 L): exact I(A:C) versus quasiparticle formula (3.52)")
    print("   %6s %12s %12s %12s %14s" % ("L", "I/L", "qp/L", "(qp-I)/lnL", "ln(1+delta)/L"))
    for L in (64, 128, 256, 512, 1024, 2048):
        u = propagator(L, J, int(0.9 * L))
        l1, I, qp, s = hp_quantities(u, L // 8, L // 4)
        print("   %6d %12.6f %12.6f %12.6f %14.6f" % (L, I / L, qp / L, (qp - I) / np.log(L), l1 / L))

    print("\n4) fixed small LA: the quasiparticle formula is NOT exact (LA=1, L=400, LD=100)")
    L, LD = 400, 100; u = propagator(L, J, 0)
    for t in range(1, 3 * L + 1):
        u = step(u, t - 1, J)
        if t in (100, 250, 300, 340, 380, 420, 500, 800, 1200):
            l1, I, qp, s = hp_quantities(u, 1, LD)
            print("   t=%4d : P_C = %.4f  I exact = %.4f  qp formula = %.4f  delta = %.4f" % (t, s[0] ** 2, I, qp, np.expm1(l1)))
