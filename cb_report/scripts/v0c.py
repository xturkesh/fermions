"""V0 with 16 INDEPENDENT basis families (one 8-tuple of qubit bases per codeword e), d=4.
   Tests whether V0 <= N needs the relation between bases for different codewords."""
import numpy as np, sys, itertools
from scipy.optimize import minimize
from lam import Ncl
from v0 import C, G1, U2
js = np.array(list(itertools.product(range(2), repeat=8)))
def gam_indep(xU):
    xU = xU.reshape(16, 8, 4)
    out = np.zeros((16, 256), dtype=complex)
    for ei in range(16):
        T = G1.astype(complex)
        for w in range(8):
            U = U2(xU[ei, w])
            T = np.moveaxis(np.tensordot(T, U.conj(), axes=([w], [0])), -1, w)
        out[ei] = T.reshape(256)
    return out
def Mmat(r, th):
    th = th.reshape(8, 2)
    Mfull = np.ones((16, 16, 256))
    for w in range(8):
        def gen(t):
            n = np.abs(np.array([np.cos(t), np.sin(t)])); return np.outer(n, n)
        if r[w] == 1: p = [gen(th[w, 0]), np.zeros((2, 2))]
        elif r[w] == 2: p = [gen(th[w, 0]), gen(th[w, 1])]
        elif r[w] == 3: p = [np.eye(2), gen(th[w, 0])]
        else: p = [np.eye(2), np.eye(2)]
        P = np.array(p)
        Mw = P[js[:, w]][:, C[:, w]][:, :, C[:, w]]
        Mfull *= np.transpose(Mw, (1, 2, 0))
    return Mfull
def v0(r, x):
    g = np.abs(gam_indep(x[:16*8*4])); M = Mmat(r, x[16*8*4:])
    return np.einsum('ej,fj,efj->', g, g, M)
if __name__ == "__main__":
    seed = int(sys.argv[1]); rng = np.random.default_rng(seed); ntr = int(sys.argv[2])
    for trial in range(ntr):
        r = rng.integers(1, 5, size=8)
        N = Ncl(r, 4)
        best = -1
        for rep in range(3):
            x0 = rng.uniform(0, 2*np.pi, size=16*8*4 + 16)
            res = minimize(lambda x: -v0(r, x), x0, method='L-BFGS-B', options={'maxiter': 200})
            best = max(best, -res.fun)
        print(tuple(int(t) for t in r), "N=", N, "sup V0 (independent bases) ~", round(best, 5), flush=True)
