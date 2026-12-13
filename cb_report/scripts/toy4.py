"""Plane toy model of (V0-LO): 4 sites, code E4 (even weight), Gamma_m = sum over additive quadruples.
   N_m(a) = #{x1^x2^x3^x4 = 0, x_i < a_i}.  Level-(m-1) register size K = 2^(m-1).
   Tests:  max over 8 independent measures mu_e in L_{m-1} (all box constraints) of
   V0 = sum_j sum_{e,e'} sqrt(mu_e(j) mu_e'(j)) prod_i pi_{i,j_i}[e_i,e'_i]   versus  N_m(r)."""
import numpy as np, sys, itertools, time
import cvxpy as cp
import scipy.sparse as sp
from scipy.optimize import minimize

CODE = np.array([c for c in itertools.product(range(2), repeat=4) if sum(c) % 2 == 0])   # 8 codewords
NC = len(CODE)

def Nquad(a, m):
    # number of (x1..x4) in [0,2^m)^4 with xor 0 and x_i < a_i
    D = 2 ** m
    cnt = 0
    for x1 in range(min(a[0], D)):
        for x2 in range(min(a[1], D)):
            for x3 in range(min(a[2], D)):
                if (x1 ^ x2 ^ x3) < a[3]: cnt += 1
    return cnt

_Ncache = {}
def Nq(a, m):
    key = (tuple(sorted(a)), m)
    if key not in _Ncache: _Ncache[key] = Nquad(sorted(a), m)
    return _Ncache[key]

def make_boxes(K, m1):
    """all boxes prod J_i (J_i nonempty subsets of [K]); returns sparse matrix (nbox, K^4) and rhs N_{m1}(|J_i|)"""
    subsets = [s for s in itertools.product(range(2), repeat=K) if sum(s) > 0]
    subs = np.array(subsets, dtype=np.int8)
    sizes = subs.sum(1)
    ns = len(subs)
    rows = []; cols = []; rhs = []
    grid = np.arange(K ** 4).reshape(K, K, K, K)
    bi = 0
    for a in range(ns):
        ia = np.nonzero(subs[a])[0]
        for b in range(ns):
            ib = np.nonzero(subs[b])[0]
            for c in range(ns):
                ic = np.nonzero(subs[c])[0]
                for d in range(ns):
                    idd = np.nonzero(subs[d])[0]
                    idx = grid[np.ix_(ia, ib, ic, idd)].ravel()
                    rows.append(np.full(len(idx), bi)); cols.append(idx)
                    rhs.append(Nq((sizes[a], sizes[b], sizes[c], sizes[d]), m1)); bi += 1
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(bi, K ** 4))
    return A, np.array(rhs, dtype=float)

def Mmat(types, th, K):
    """types[i][j] in {0,1,2}; th[i][j] angle for generic. returns M (NC, NC, K^4)"""
    M = np.ones((NC, NC) + (K,) * 4)
    for i in range(4):
        P = np.zeros((K, 2, 2))
        for j in range(K):
            if types[i][j] == 1:
                n = np.abs(np.array([np.cos(th[i][j]), np.sin(th[i][j])])); P[j] = np.outer(n, n)
            elif types[i][j] == 2: P[j] = np.eye(2)
        Mi = P[:, CODE[:, i]][:, :, CODE[:, i]]            # (K, NC, NC)
        shape = [1, 1, 1, 1]; shape[i] = K
        M = M * np.transpose(Mi, (1, 2, 0)).reshape((NC, NC) + tuple(shape))
    # plane structure: the state on a plane is the MIXTURE over cosets {a, a+1111}: keep only e'=e or e'=e+1111
    mask = np.zeros((NC, NC))
    for e in range(NC):
        for f in range(NC):
            if (CODE[e] == CODE[f]).all() or ((CODE[e] + CODE[f]) % 2 == 1).all(): mask[e, f] = 1
    return (M * mask.reshape((NC, NC, 1, 1, 1, 1))).reshape(NC, NC, K ** 4)

def solve_mu(M, A, rhs, verbose=False, solver=None):
    n = M.shape[2]
    mu = cp.Variable((NC, n), nonneg=True)
    cons = [A @ mu[e, :] <= rhs for e in range(NC)]
    lin = cp.sum(cp.multiply(np.array([M[e, e, :] for e in range(NC)]), mu))
    E1, E2, J = np.nonzero(np.triu(np.ones((NC, NC)), 1)[:, :, None] * (M > 1e-12))
    if len(E1) > 0:
        wts = M[E1, E2, J]
        a = mu[E1, J]; b = mu[E2, J]
        t = cp.Variable(len(E1), nonneg=True)
        cons.append(cp.SOC(a + b, cp.vstack([2 * t, a - b]), axis=0))
        obj = lin + 2 * cp.sum(cp.multiply(wts, t))
    else:
        obj = lin
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=solver or cp.CLARABEL, verbose=verbose)
    return prob.value, mu.value

def v0val(types, th, K, mu):
    M = Mmat(types, th, K); g = np.sqrt(np.maximum(mu, 0))
    return np.einsum('ej,fj,efj->', g, g, M)

def rank_of(types):
    return [sum(t for t in types[i]) for i in range(4)]

if __name__ == "__main__":
    K = int(sys.argv[1]); seed = int(sys.argv[2]); ntr = int(sys.argv[3])
    m = int(np.log2(K)) + 1
    rng = np.random.default_rng(seed)
    t0 = time.time(); A, rhs = make_boxes(K, m - 1); print("boxes", A.shape, "time %.1f" % (time.time() - t0), flush=True)
    for trial in range(ntr):
        types = rng.choice([0, 1, 1, 1, 2, 2], size=(4, K))
        if len(sys.argv) > 4 and sys.argv[4] == 'g2': types = rng.choice([1, 1, 2], size=(4, K))
        r = rank_of(types); N = Nq(tuple(r), m)
        if N == 0: continue
        best = -1
        for rep in range(2):
            th = rng.uniform(0, np.pi / 2, size=(4, K))
            if rep == 1: th = rng.choice([0.0, np.pi / 2], size=(4, K)) + 0.2 * rng.standard_normal((4, K))
            th = np.clip(th, 0, np.pi / 2)
            for it in range(4):
                t0 = time.time()
                M = Mmat(types, th, K)
                val, mu = solve_mu(M, A, rhs)
                f = lambda x: -v0val(types, np.clip(x.reshape(4, K), 0, np.pi / 2), K, mu)
                res = minimize(f, th.ravel(), method='L-BFGS-B', bounds=[(0, np.pi / 2)] * (4 * K), options=dict(maxiter=60))
                th = res.x.reshape(4, K)
                print("   rep %d it %d convex max over mu: %.6f  after angle step: %.6f  time %.1f" % (rep, it, val, -res.fun, time.time() - t0), flush=True)
                best = max(best, val)
                if abs(-res.fun - val) < 1e-7: break
        print("types", types.tolist(), "r", r, "N=", N, " sup V0 ~ %.6f" % best, "VIOLATION" if best > N + 1e-5 else "", flush=True)
