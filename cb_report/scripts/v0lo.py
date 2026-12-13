"""Test of (V0-LO) at K=2: maximise the concave phase-free functional
   V0[mu] = sum_j sum_{e,e'} M_{ee'}(j) sqrt(mu_e(j) mu_e'(j))
   over 16 INDEPENDENT measures mu_e on {0,1}^8, each satisfying all level-1 box constraints
   mu(box fixing sites S) <= 2^(4-rank S), then ascend in the angles."""
import numpy as np, sys, itertools, time
import cvxpy as cp
import scipy.sparse as sp
from scipy.optimize import minimize
from lam import Ncl
from v0 import C
js = np.array(list(itertools.product(range(2), repeat=8)))          # (256, 8)
def affrank(S):
    # affine rank of a set S of vertices of F_2^3 (0 if empty)
    if len(S) == 0: return 0
    pts = [np.array([(w >> i) & 1 for i in range(3)] + [1]) for w in S]
    Mx = np.array(pts) % 2
    # rank over GF(2)
    Mx = Mx.copy(); rk = 0
    for col in range(4):
        piv = None
        for row in range(rk, Mx.shape[0]):
            if Mx[row, col]: piv = row; break
        if piv is None: continue
        Mx[[rk, piv]] = Mx[[piv, rk]]
        for row in range(Mx.shape[0]):
            if row != rk and Mx[row, col]: Mx[row] ^= Mx[rk]
        rk += 1
    return rk
# box constraints
rows = []; cols = []; rhs = []
bi = 0
for spec in itertools.product(range(3), repeat=8):       # 0: fixed 0, 1: fixed 1, 2: free
    S = [w for w in range(8) if spec[w] < 2]
    mask = np.ones(256, dtype=bool)
    for w in S: mask &= (js[:, w] == spec[w])
    idx = np.nonzero(mask)[0]
    rows += [bi] * len(idx); cols += list(idx); rhs.append(2.0 ** (4 - affrank(S))); bi += 1
Abox = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(bi, 256)); rhs = np.array(rhs)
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
def solve_mu(M, verbose=False):
    mu = cp.Variable((16, 256), nonneg=True)
    cons = [Abox @ mu[e, :] <= rhs for e in range(16)]
    lin = cp.sum(cp.multiply(np.array([M[e, e, :] for e in range(16)]), mu))
    # off-diagonal: pairs with nonzero weight
    E1, E2, J = np.nonzero(np.triu(np.ones((16, 16)), 1)[:, :, None] * (M > 1e-12))
    if len(E1) > 0:
        wts = M[E1, E2, J]
        a = mu[E1, J]; b = mu[E2, J]
        t = cp.Variable(len(E1), nonneg=True)
        # t <= sqrt(a b)  <=>  || (2t, a-b) || <= a+b
        cons.append(cp.SOC(a + b, cp.vstack([2 * t, a - b]), axis=0))
        obj = lin + 2 * cp.sum(cp.multiply(wts, t))
    else:
        obj = lin
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL, verbose=verbose)
    return prob.value, mu.value
def v0val(r, th, mu):
    M = Mmat(r, th); g = np.sqrt(np.maximum(mu, 0))
    return np.einsum('ej,fj,efj->', g, g, M)
if __name__ == "__main__":
    seed = int(sys.argv[1]); rng = np.random.default_rng(seed); ntr = int(sys.argv[2])
    for trial in range(ntr):
        r = rng.integers(1, 5, size=8)
        if len(sys.argv) > 3: r = np.array([int(c) for c in sys.argv[3]])
        N = Ncl(r, 4)
        best = -1
        for rep in range(2):
            th = rng.uniform(0, np.pi / 2, size=16)
            val = -1
            for it in range(6):
                t0 = time.time()
                val, mu = solve_mu(Mmat(r, th))
                res = minimize(lambda t: -v0val(r, t, mu), th, method='L-BFGS-B', bounds=[(0, np.pi / 2)] * 16, options={'maxiter': 50})
                th = res.x
                print("   it", it, "convex max over mu:", round(val, 6), " after angle step:", round(-res.fun, 6), " time", round(time.time() - t0, 1), flush=True)
            best = max(best, val)
        print(tuple(int(t) for t in r), "N=", N, "sup V0 over LO-good tuples ~", round(best, 6), flush=True)
