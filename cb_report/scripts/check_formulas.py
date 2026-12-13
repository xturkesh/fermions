"""Numerical checks of two exact formulas used in the report."""
import numpy as np, itertools
from lam import Lam, codewords
rng = np.random.default_rng(3)
def rand_proj(d, r, cplx=True):
    A = rng.standard_normal((d, r)) + (1j * rng.standard_normal((d, r)) if cplx else 0)
    Q, _ = np.linalg.qr(A); return Q @ Q.conj().T
for d in [2, 4]:
    # (1) Lambda = Tr[ P_B  W^dag  (P_{B^c})^T  W ]  with B = sites {0,1,2,4} (x, x+h, x+k, x+l), B^c = {3,5,6,7}
    L = codewords(d)
    B = [0, 1, 2, 4]; Bc = [3, 5, 6, 7]
    idxB = L[:, B[0]] * d ** 3 + L[:, B[1]] * d ** 2 + L[:, B[2]] * d + L[:, B[3]]
    idxC = L[:, Bc[0]] * d ** 3 + L[:, Bc[1]] * d ** 2 + L[:, Bc[2]] * d + L[:, Bc[3]]
    W = np.zeros((d ** 4, d ** 4)); W[idxC, idxB] = 1          # W |x_B> = |phi(B^c)>
    assert np.allclose(W @ W.T, np.eye(d ** 4))
    rs = rng.integers(1, d + 1, size=8)
    Ps = [rand_proj(d, rs[w]) for w in range(8)]
    kron = lambda ms: np.kron(np.kron(np.kron(ms[0], ms[1]), ms[2]), ms[3])
    PB = kron([Ps[w] for w in B]); PC = kron([Ps[w].T for w in Bc])
    print("d=%d  Lam = %.10f   Tr[P_B W^T P_C^T W] = %.10f" % (d, Lam(Ps).real, np.trace(PB @ W.T @ PC @ W).real))
    # (2) plane formula: sites {0,1,2,3} (third bit 0) projectors, identity elsewhere:  Lam = d^{-1} sum_V prod_i Tr(P_i V)
    X = np.array([[0, 1], [1, 0]]); Z = np.diag([1, -1]); Y = 1j * X @ Z; I2 = np.eye(2)
    paulis1 = [I2, X, Y, Z]
    m = int(np.log2(d))
    paulis = []
    for combo in itertools.product(range(4), repeat=m):
        V = np.array([[1.0]])
        for c in combo: V = np.kron(V, paulis1[c])
        paulis.append(V)
    Ms = [Ps[w] if w < 4 else np.eye(d) for w in range(8)]
    lhs = Lam(Ms).real
    rhs = sum(np.prod([np.trace(Ps[w] @ V) for w in range(4)]) for V in paulis).real / d
    print("d=%d  plane: Lam = %.10f   d^-1 sum_V prod Tr(P_i V) = %.10f" % (d, lhs, rhs))
