"""(V0-LO^1) at K=2 for the cube: 16 independent measures in L_1 with FULL MASS 16."""
import numpy as np, sys, itertools, time
import cvxpy as cp
from scipy.optimize import minimize
from lam import Ncl
from v0lo import Abox, rhs, Mmat, v0val
def solve_mu1(M, norm=True):
    mu = cp.Variable((16, 256), nonneg=True)
    cons = [Abox @ mu[e, :] <= rhs for e in range(16)]
    if norm: cons += [cp.sum(mu[e, :]) == 16 for e in range(16)]
    lin = cp.sum(cp.multiply(np.array([M[e, e, :] for e in range(16)]), mu))
    E1, E2, J = np.nonzero(np.triu(np.ones((16, 16)), 1)[:, :, None] * (M > 1e-12))
    if len(E1) > 0:
        wts = M[E1, E2, J]
        a = mu[E1, J]; b = mu[E2, J]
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
    norm = not (len(sys.argv) > 4 and sys.argv[4] == 'nonorm')
    for trial in range(ntr):
        r = rng.integers(1, 5, size=8)
        if len(sys.argv) > 3 and sys.argv[3] != 'rand': r = np.array([int(c) for c in sys.argv[3]])
        N = Ncl(r, 4); best = -1
        for rep in range(3):
            th = rng.uniform(0, np.pi / 2, size=16)
            for it in range(15):
                t0 = time.time()
                val, mu = solve_mu1(Mmat(r, th), norm)
                res = minimize(lambda t: -v0val(r, t, mu), th, method='L-BFGS-B', bounds=[(0, np.pi / 2)] * 16, options={'maxiter': 60})
                th = res.x
                if abs(-res.fun - val) < 1e-7: break
            print("   rep", rep, "its", it, "val", round(val, 6), flush=True)
            best = max(best, val)
        print(tuple(int(t) for t in r), "N=", N, "sup V0 (norm=%s) ~" % norm, round(best, 6), "VIOLATION" if best > N + 1e-4 else "", flush=True)
