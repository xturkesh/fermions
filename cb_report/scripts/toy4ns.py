"""Plane toy with no-signaling: behaviours nu_x, x in {0,1}^4, each in L_{m-1}, no-signaling, V0 uses even x."""
import numpy as np, sys, itertools, time
import cvxpy as cp
import scipy.sparse as sp
from scipy.optimize import minimize
from toy4 import CODE, NC, Nq, make_boxes, Mmat, v0val, rank_of
ALLX = np.array(list(itertools.product(range(2), repeat=4)))
EVEN = [k for k in range(16) if ALLX[k].sum() % 2 == 0]
assert all((ALLX[EVEN[e]] == CODE[e]).all() for e in range(NC))
def ns_matrices(K):
    """for each site i: matrix summing over j_i  (K^3 x K^4)"""
    grid = np.arange(K ** 4).reshape(K, K, K, K)
    mats = []
    for i in range(4):
        g = np.moveaxis(grid, i, 0).reshape(K, -1)       # (K, K^3)
        rows = np.tile(np.arange(K ** 3), K); cols = g.ravel()
        mats.append(sp.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(K ** 3, K ** 4)))
    return mats
def solve_ns(M, A, rhs, K, normalize=True, verbose=False):
    n = K ** 4
    mu = cp.Variable((16, n), nonneg=True)
    cons = [A @ mu[x, :] <= rhs for x in range(16)]
    mats = ns_matrices(K)
    for x in range(16):
        for i in range(4):
            if ALLX[x, i] == 0:
                y = x + (1 << (3 - i))           # flip bit i (lex order: site 0 is the most significant)
                assert (ALLX[y] == ALLX[x] + np.eye(4, dtype=int)[i]).all()
                cons.append(mats[i] @ mu[x, :] == mats[i] @ mu[y, :])
    if normalize:
        cons.append(cp.sum(mu[0, :]) == Nq((K, K, K, K), int(np.log2(K))))
    me = [mu[EVEN[e], :] for e in range(NC)]
    lin = sum(M[e, e, :] @ me[e] for e in range(NC))
    E1, E2, J = np.nonzero(np.triu(np.ones((NC, NC)), 1)[:, :, None] * (M > 1e-12))
    if len(E1) > 0:
        wts = M[E1, E2, J]
        mm = cp.vstack(me)
        a = mm[E1, J]; b = mm[E2, J]
        t = cp.Variable(len(E1), nonneg=True)
        cons.append(cp.SOC(a + b, cp.vstack([2 * t, a - b]), axis=0))
        obj = lin + 2 * cp.sum(cp.multiply(wts, t))
    else: obj = lin
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL, verbose=verbose)
    return prob.value, mu.value
if __name__ == "__main__":
    K = int(sys.argv[1]); seed = int(sys.argv[2]); ntr = int(sys.argv[3])
    m = int(np.log2(K)) + 1
    rng = np.random.default_rng(seed)
    A, rhs = make_boxes(K, m - 1)
    fixed = None
    if len(sys.argv) > 4: fixed = eval(sys.argv[4])
    for trial in range(ntr):
        types = rng.choice([0, 1, 1, 1, 2, 2], size=(4, K)) if fixed is None else np.array(fixed)
        r = rank_of(types); N = Nq(tuple(r), m)
        if N == 0: continue
        best = -1
        for rep in range(3):
            th = rng.uniform(0, np.pi / 2, size=(4, K))
            for it in range(25):
                t0 = time.time()
                M = Mmat(types, th, K)
                val, mu = solve_ns(M, A, rhs, K)
                mue = mu[EVEN, :]
                f = lambda x: -v0val(types, np.clip(x.reshape(4, K), 0, np.pi / 2), K, mue)
                res = minimize(f, th.ravel(), method='L-BFGS-B', bounds=[(0, np.pi / 2)] * (4 * K), options=dict(maxiter=60))
                th = res.x.reshape(4, K)
                if abs(-res.fun - val) < 1e-8: break
            print("   rep %d its %d  NS convex max: %.6f" % (rep, it, val), flush=True)
            best = max(best, val)
        print("types", np.array(types).tolist(), "r", [int(x) for x in r], "N=", N, " sup V0(NS) ~ %.6f" % best, "VIOLATION" if best > N + 1e-5 else "", flush=True)
