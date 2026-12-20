"""
Test of the Schmidt-rank conjecture for DU2 gates (thesis Sec. 4.1, conjecture of [RRC24]):
"the only allowed Schmidt ranks for entangling DU2 gates are the non-trivial factors of q^2".

For every target rank R we minimise
     F = res_DU2(U) + w [ (p2 - q^4/R)^2 + (p3 - q^6/R^2)^2 ],   p_k = tr[(M M^+)^k],
M the reshuffled gate; the penalty vanishes iff the Schmidt spectrum is flat with rank R
(DU2 gates are known to have a flat spectrum, so the penalty only selects the rank).

usage: python search_du2_rank.py q nstarts [seed] [R ...]
"""
import sys, json, time
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from scipy.optimize import minimize
import hierarchy as H

q = int(sys.argv[1]); nstarts = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
ranks = [int(a) for a in sys.argv[4:]] or list(range(2, q * q))
d = q * q
import os
WEIGHT = float(os.environ.get("WEIGHT", "1.0"))


def unitary(x):
    A = (x[:d * d] + 1j * x[d * d:]).reshape(d, d)
    Hm = (A + jnp.conj(A).T) / 2
    w, v = jnp.linalg.eigh(Hm)
    return (v * jnp.exp(1j * w)) @ jnp.conj(v).T


def moments(U):
    M = U.reshape(q, q, q, q).transpose(0, 2, 1, 3).reshape(d, d)
    G = M @ jnp.conj(M).T
    G2 = G @ G
    return jnp.real(jnp.trace(G2)), jnp.real(jnp.trace(G2 @ G))


def make(R, w):
    def loss(x):
        U = unitary(x)
        p2, p3 = moments(U)
        return H.res_DUk(U, q, 2, jnp) + w * ((p2 - q ** 4 / R) ** 2 + (p3 - q ** 6 / R ** 2) ** 2) / q ** 8
    f = jax.jit(loss); g = jax.jit(jax.grad(loss))
    return lambda x: (float(f(x)), np.asarray(g(x), dtype=float))


rng = np.random.default_rng(seed)
out = {}
for R in ranks:
    fg = make(R, WEIGHT)
    best, nsol, t0, vals = np.inf, 0, time.time(), []
    for it in range(nstarts):
        x0 = rng.normal(size=2 * d * d) * rng.choice([0.5, 1.5, 4.0])
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=6000, ftol=1e-30, gtol=1e-13))
        vals.append(r.fun)
        if r.fun < best:
            best = r.fun; xb = r.x
        nsol += r.fun < 1e-14
    U = np.asarray(unitary(jnp.asarray(xb)))
    sv = H.schmidt_values(U, q)
    print("q=%d R=%d : best F = %.3e, #exact solutions %d/%d, DU2 residual of best %.2e, its Schmidt^2 %s  [%.0fs]"
          % (q, R, best, nsol, nstarts, float(H.res_DUk(U, q, 2)), np.round(sv ** 2, 3), time.time() - t0), flush=True)
    out[R] = dict(best=float(best), nsol=int(nsol), vals=sorted(vals)[:10], schmidt2=(sv ** 2).tolist(),
                  U_re=U.real.tolist(), U_im=U.imag.tolist())
json.dump(out, open('du2_rank_q%d_seed%d.json' % (q, seed), 'w'))
