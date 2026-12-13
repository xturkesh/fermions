"""Plane toy, K general, constraint generation. Modes: 'ind' independent tuples (8 measures), 'ns' no-signaling behaviours (16)."""
import numpy as np, sys, itertools, time
import cvxpy as cp
import scipy.sparse as sp
from scipy.optimize import minimize
from toy4 import CODE, NC, Nq, make_boxes, Mmat, v0val, rank_of
from toy4ns import ALLX, EVEN, ns_matrices

class Solver:
    def __init__(self, K, mode):
        self.K = K; self.mode = mode; self.m1 = int(np.log2(K))
        self.A, self.rhs = make_boxes(K, self.m1)
        self.nx = 16 if mode == 'ns' else NC
        self.sel = list(range(16)) if mode == 'ns' else EVEN
        # initial active set: boxes whose sizes are all in {1, K}
        sizes = np.asarray(self.A.sum(1)).ravel()
        self.active = [set(np.nonzero((sizes <= 1) | (sizes == K ** 4))[0].tolist()) for _ in range(self.nx)]
        self.mats = ns_matrices(K)
        if mode == 'ns':
            import scipy.linalg as sla
            n = K ** 4; blocks = []
            for x in range(16):
                for i in range(4):
                    if ALLX[x, i] == 0:
                        y = x + (1 << (3 - i))
                        row = sp.lil_matrix((K ** 3, 16 * n))
                        row[:, x * n:(x + 1) * n] = self.mats[i]; row[:, y * n:(y + 1) * n] = -self.mats[i]
                        blocks.append(row.tocsr())
            norm = sp.lil_matrix((1, 16 * n)); norm[0, :n] = 1
            Eq = sp.vstack(blocks + [norm.tocsr()]).toarray()
            beq = np.zeros(Eq.shape[0]); beq[-1] = Nq((K, K, K, K), self.m1)
            Q, R, piv = sla.qr(Eq.T, mode='economic', pivoting=True)
            rk = int((np.abs(np.diag(R)) > 1e-9).sum())
            keep = np.sort(piv[:rk])
            self.Eq = sp.csr_matrix(Eq[keep]); self.beq = beq[keep]
            print("NS equalities: %d rows, rank %d" % (Eq.shape[0], rk), flush=True)
    def solve(self, M, maxrounds=60, tol=1e-6, verbose=False):
        K = self.K; n = K ** 4
        for rnd in range(maxrounds):
            mu = cp.Variable((self.nx, n), nonneg=True)
            cons = []
            for x in range(self.nx):
                idx = sorted(self.active[x])
                cons.append(self.A[idx] @ mu[x, :] <= self.rhs[idx])
            if self.mode == 'ns':
                cons.append(self.Eq @ cp.reshape(mu, (16 * n,), order='C') == self.beq)
                me = [mu[EVEN[e], :] for e in range(NC)]
            else:
                me = [mu[e, :] for e in range(NC)]
                if self.mode == 'indn':
                    for e in range(NC): cons.append(cp.sum(mu[e, :]) == Nq((K, K, K, K), self.m1))
            lin = sum(M[e, e, :] @ me[e] for e in range(NC))
            E1, E2, J = np.nonzero(np.triu(np.ones((NC, NC)), 1)[:, :, None] * (M > 1e-12))
            if len(E1) > 0:
                wts = M[E1, E2, J]; mm = cp.vstack(me)
                a = mm[E1, J]; b = mm[E2, J]
                t = cp.Variable(len(E1), nonneg=True)
                cons.append(cp.SOC(a + b, cp.vstack([2 * t, a - b]), axis=0))
                obj = lin + 2 * cp.sum(cp.multiply(wts, t))
            else: obj = lin
            prob = cp.Problem(cp.Maximize(obj), cons)
            try:
                prob.solve(solver=cp.CLARABEL, verbose=False)
                if mu.value is None: raise Exception("no value")
            except Exception as ex:
                try:
                    prob.solve(solver=cp.CLARABEL, verbose=False, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, static_regularization_constant=1e-7)
                    if mu.value is None: raise Exception("no value")
                except Exception as ex2:
                    prob.solve(solver=cp.SCS, verbose=False, eps=1e-6, max_iters=200000)
                    print("      (SCS fallback, status %s)" % prob.status, flush=True)
            muv = np.maximum(mu.value, 0)
            nadd = 0
            for x in range(self.nx):
                viol = self.A @ muv[x] - self.rhs
                bad = np.nonzero(viol > tol)[0]
                if len(bad) > 400: bad = bad[np.argsort(-viol[bad])[:400]]
                new = set(bad.tolist()) - self.active[x]
                nadd += len(new); self.active[x] |= new
            if verbose: print("      round", rnd, "value", prob.value, "added", nadd, flush=True)
            if nadd == 0: break
        mue = muv[EVEN, :] if self.mode == 'ns' else muv
        return prob.value, mue

if __name__ == "__main__":
    K = int(sys.argv[1]); mode = sys.argv[2]; seed = int(sys.argv[3]); ntr = int(sys.argv[4])
    m = int(np.log2(K)) + 1
    rng = np.random.default_rng(seed)
    S = Solver(K, mode)
    print("boxes", S.A.shape, flush=True)
    fixed = eval(sys.argv[5]) if len(sys.argv) > 5 else None
    for trial in range(ntr):
        types = rng.choice([0, 1, 1, 1, 2, 2], size=(4, K)) if fixed is None else np.array(fixed)
        r = rank_of(types); N = Nq(tuple(int(x) for x in r), m)
        if N == 0: continue
        best = -1
        for rep in range(2):
            th = rng.uniform(0, np.pi / 2, size=(4, K))
            for it in range(12):
                t0 = time.time()
                M = Mmat(types, th, K)
                val, mue = S.solve(M)
                f = lambda x: -v0val(types, np.clip(x.reshape(4, K), 0, np.pi / 2), K, mue)
                res = minimize(f, th.ravel(), method='L-BFGS-B', bounds=[(0, np.pi / 2)] * (4 * K), options=dict(maxiter=60))
                th = res.x.reshape(4, K)
                print("   rep %d it %d  %s convex max: %.6f  after angles %.6f  (N=%d) time %.1f active %d" % (rep, it, mode, val, -res.fun, N, time.time() - t0, sum(len(a) for a in S.active)), flush=True)
                if abs(-res.fun - val) < 1e-7: break
            best = max(best, val)
        print("types", np.array(types).tolist(), "r", [int(x) for x in r], "N=", N, " sup V0(%s) ~ %.6f" % (mode, best), "VIOLATION" if best > N + 1e-4 else "", flush=True)
