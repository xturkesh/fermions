"""Compare, for d=4: Lambda, V0 (phase-free), dagger_geo = sum_{e,e'} sqrt(A_ee' A_e'e), dagger = sum A_ee'.
   A_ee' = sum_j |gam_e(j)|^2 |M_ee'(j)|."""
import numpy as np, sys, itertools
from scipy.optimize import minimize
from lam import Ncl
from v0 import C, G1, U2, gammas
js = np.array(list(itertools.product(range(2), repeat=8)))
def build(r, x):
    x = x.reshape(8, 10)
    Us = [[U2(x[w, 0:4]), U2(x[w, 4:8])] for w in range(8)]
    gam = gammas(Us).reshape(16, 256)
    Mfull = np.ones((16, 16, 256))
    for w in range(8):
        th = x[w, 8:10]
        def gen(t):
            n = np.abs(np.array([np.cos(t), np.sin(t)])); return np.outer(n, n)
        if r[w] == 1: p = [gen(th[0]), np.zeros((2, 2))]
        elif r[w] == 2: p = [gen(th[0]), gen(th[1])]
        elif r[w] == 3: p = [np.eye(2), gen(th[0])]
        else: p = [np.eye(2), np.eye(2)]
        P = np.array(p)
        Mw = P[js[:, w]][:, C[:, w]][:, :, C[:, w]]
        Mfull *= np.transpose(Mw, (1, 2, 0))
    return gam, Mfull
def quantities(r, x):
    g, M = build(r, x)
    ga = np.abs(g)
    lam = np.einsum('ej,fj,efj->', g.conj(), g, M).real
    v0 = np.einsum('ej,fj,efj->', ga, ga, M)
    A = np.einsum('ej,efj->ef', ga**2, M)
    dgeo = np.sqrt(np.maximum(A * A.T, 0)).sum()
    dag = A.sum()
    return lam, v0, dgeo, dag
if __name__ == "__main__":
    seed = int(sys.argv[1]); rng = np.random.default_rng(seed); ntr = int(sys.argv[2]); which = int(sys.argv[3])
    for trial in range(ntr):
        r = rng.integers(1, 5, size=8)
        N = Ncl(r, 4)
        best = (-1, None)
        for rep in range(4):
            x0 = rng.uniform(0, 2*np.pi, size=80)
            res = minimize(lambda x: -quantities(r, x)[which], x0, method='L-BFGS-B', options={'maxiter': 300})
            if -res.fun > best[0]: best = (-res.fun, res.x)
        q = quantities(r, best[1])
        print(tuple(int(t) for t in r), "N=", N, "sup[%d]~" % which, round(best[0], 5), " (lam,v0,dgeo,dag)=", tuple(round(float(t), 4) for t in q), flush=True)
