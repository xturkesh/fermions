"""Independent verification of the counterexample to the un-normalised (V0-LO) at K=2 in the cube,
   pattern r = (3,3,1,2,4,4,4,4)."""
import numpy as np, itertools
from v0lo import Abox, rhs, Mmat, v0val, solve_mu
from scipy.optimize import minimize
from lam import Ncl
r = np.array([3, 3, 1, 2, 4, 4, 4, 4]); N = Ncl(r, 4)
best = None
for seed in range(4):
    rng = np.random.default_rng(100 + seed)
    th = rng.uniform(0, np.pi / 2, size=16)
    for it in range(25):
        val, mu = solve_mu(Mmat(r, th))
        res = minimize(lambda t: -v0val(r, t, mu), th, method='L-BFGS-B', bounds=[(0, np.pi / 2)] * 16, options={'maxiter': 80})
        th = res.x
        if abs(-res.fun - val) < 1e-8: break
    print("seed", seed, "its", it, "val", val, flush=True)
    if best is None or val > best[0]: best = (val, th.copy(), mu.copy())
val, th, mu = best
mu = np.maximum(mu, 0)
# make exactly feasible: scale down by the max ratio
ratio = max((Abox @ mu[e] / rhs).max() for e in range(16))
mu2 = mu / max(ratio, 1.0)
viol = max((Abox @ mu2[e] - rhs).max() for e in range(16))
print("N =", N, " solver value =", val, " max ratio before scaling =", ratio)
print("after exact rescaling: max box violation =", viol, "  V0 =", v0val(r, th, mu2), " masses:", np.round(mu2.sum(1), 4))
np.savez('counterexample_V0LO_33124444.npz', r=r, theta=th, mu=mu2)
