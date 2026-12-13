"""(V0-LO^1) at K=2 for the cube with GENERAL Halmos types per site: types[w][j] in {0 (zero), 1 (generic angle), 2 (identity)}."""
import numpy as np, sys, itertools, time
import cvxpy as cp
from scipy.optimize import minimize
from lam import Ncl
from v0 import C
from v0lo import Abox, rhs, js
def MmatG(types, th):
    th = np.asarray(th).reshape(8, 2)
    Mfull = np.ones((16, 16, 256))
    for w in range(8):
        P = np.zeros((2, 2, 2))
        for j in range(2):
            if types[w][j] == 1:
                n = np.abs(np.array([np.cos(th[w, j]), np.sin(th[w, j])])); P[j] = np.outer(n, n)
            elif types[w][j] == 2: P[j] = np.eye(2)
        Mw = P[js[:, w]][:, C[:, w]][:, :, C[:, w]]
        Mfull *= np.transpose(Mw, (1, 2, 0))
    return Mfull
def v0valG(types, th, mu):
    M = MmatG(types, th); g = np.sqrt(np.maximum(mu, 0))
    return np.einsum('ej,fj,efj->', g, g, M)
def solve(M, norm=True):
    mu = cp.Variable((16, 256), nonneg=True)
    cons = [Abox @ mu[e, :] <= rhs for e in range(16)]
    if norm: cons += [cp.sum(mu[e, :]) == 16 for e in range(16)]
    lin = cp.sum(cp.multiply(np.array([M[e, e, :] for e in range(16)]), mu))
    E1, E2, J = np.nonzero(np.triu(np.ones((16, 16)), 1)[:, :, None] * (M > 1e-12))
    if len(E1) > 0:
        wts = M[E1, E2, J]; a = mu[E1, J]; b = mu[E2, J]
        t = cp.Variable(len(E1), nonneg=True)
        cons.append(cp.SOC(a + b, cp.vstack([2 * t, a - b]), axis=0))
        obj = lin + 2 * cp.sum(cp.multiply(wts, t))
    else: obj = lin
    prob = cp.Problem(cp.Maximize(obj), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
        if mu.value is None: raise Exception("x")
    except Exception:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=100000)
    return prob.value, np.maximum(mu.value, 0)
if __name__ == "__main__":
    seed = int(sys.argv[1]); rng = np.random.default_rng(seed); ntr = int(sys.argv[2])
    norm = not (len(sys.argv) > 3 and sys.argv[3] == 'nonorm')
    for trial in range(ntr):
        types = rng.choice([0, 1, 1, 2, 2], size=(8, 2))
        r = types.sum(1)
        if r.min() == 0: continue
        N = Ncl(r, 4); best = -1
        for rep in range(3):
            th = rng.uniform(0, np.pi / 2, size=16)
            for it in range(15):
                val, mu = solve(MmatG(types, th), norm)
                res = minimize(lambda t: -v0valG(types, t, mu), th, method='L-BFGS-B', bounds=[(0, np.pi / 2)] * 16, options={'maxiter': 60})
                th = res.x
                if abs(-res.fun - val) < 1e-7: break
            best = max(best, val)
        print("types", "".join("%d%d|" % (t[0], t[1]) for t in types), "r", "".join(map(str, r)), "N=", N, "sup V0 (norm=%s) ~ %.6f" % (norm, best), "VIOLATION" if best > N + 1e-4 else "", flush=True)
