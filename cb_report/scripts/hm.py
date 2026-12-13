"""Harmonic-mean base-bound dominators at K=2 (cube).
   c_e(j) = [ avg over maximal affinely independent subsets S' of S_j of 1/prod_{w in S'} tau_{w,j_w}(e_w) ]^{-1}
   Test:  sum_e h_{L^1}(c_e)  <=  N_2(r) ?   (h = support function of full-mass LO-good polytope)"""
import numpy as np, sys, itertools, time
import cvxpy as cp
from lam import Ncl
from v0 import C
from v0lo import Abox, rhs, js, affrank, Mmat
from splitcert import types_of
from v0lo1 import solve_mu1

def indep_max_subsets(S):
    k = affrank(S)
    return [T for T in itertools.combinations(S, k) if affrank(list(T)) == k]

_cache = {}
def subsets_of(S):
    key = tuple(S)
    if key not in _cache: _cache[key] = indep_max_subsets(list(S))
    return _cache[key]

def hm_dominators(r, th, weights='uniform'):
    """returns c (16, 256)"""
    ty = types_of(r)
    gen = [(w, j) for w in range(8) for j in range(2) if ty[w][j] == 1]
    tau = {gen[k]: np.array([np.cos(th[k]) ** 2, np.sin(th[k]) ** 2]) for k in range(len(gen))}
    c = np.zeros((16, 256))
    for ji in range(256):
        j = js[ji]
        if any(ty[w][j[w]] == 0 for w in range(8)): continue
        S = [w for w in range(8) if ty[w][j[w]] == 1]
        subs = subsets_of(S)
        for e in range(16):
            inv = 0.0; zero = False
            for T in subs:
                p = 1.0
                for w in T: p *= tau[(w, j[w])][C[e, w]]
                if p <= 1e-300: zero = True; break
                inv += 1.0 / p
            c[e, ji] = 0.0 if zero else len(subs) / inv
    return c

def support_fn(cvec):
    mu = cp.Variable(256, nonneg=True)
    prob = cp.Problem(cp.Maximize(cvec @ mu), [Abox @ mu <= rhs, cp.sum(mu) == 16])
    prob.solve(solver=cp.CLARABEL)
    return prob.value

def total_bound(r, th):
    c = hm_dominators(r, th)
    return sum(support_fn(c[e]) for e in range(16))

if __name__ == "__main__":
    r = np.array([int(x) for x in sys.argv[1]]); N = Ncl(r, 4)
    ty = types_of(r); ng = sum(1 for w in range(8) for j in range(2) if ty[w][j] == 1)
    mode = sys.argv[2]
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    if mode == 'eq':
        for t in [0.05, 0.15, 0.3, 0.5, 0.65, np.pi / 4, 1.0, 1.3, 1.5]:
            t0 = time.time(); b = total_bound(r, np.full(ng, t))
            print("theta=%.3f  HM bound = %.5f   N = %s   time %.1f" % (t, b, N, time.time() - t0), flush=True)
    else:
        n = int(sys.argv[4]); worst = -1
        for it in range(n):
            th = rng.uniform(0, np.pi / 2, size=ng)
            if it % 3 == 1: th = np.clip(np.where(rng.random(ng) < 0.5, 0.1, np.pi / 2 - 0.1) + 0.05 * rng.standard_normal(ng), 0.01, np.pi / 2 - 0.01)
            if it % 3 == 2: th = rng.choice([0.05, np.pi / 4, np.pi / 2 - 0.05], size=ng)
            b = total_bound(r, th); worst = max(worst, b)
            th16 = np.zeros(16)
            print("rand%d  HM bound = %.5f   N = %s" % (it, b, N), "EXCEEDS" if b > N + 1e-6 else "", flush=True)
        print("WORST", worst, "N", N)
