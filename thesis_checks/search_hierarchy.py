"""
Multi-start search for solutions of hierarchy conditions over U(q^2).

usage: python search_hierarchy.py <q> <condition> <nstarts> [seed]
  condition in {FDU3, DUs3, DU3, DU2}
Every converged solution is classified as product / DU / DU2 / other.
"""
import sys, json, time
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from scipy.optimize import minimize
import hierarchy as H

q = int(sys.argv[1]); cond = sys.argv[2]; nstarts = int(sys.argv[3])
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
d = q * q


def unitary(x):
    A = (x[:d * d] + 1j * x[d * d:]).reshape(d, d)
    Hm = (A + jnp.conj(A).T) / 2
    w, v = jnp.linalg.eigh(Hm)
    return (v * jnp.exp(1j * w)) @ jnp.conj(v).T


LOSS = dict(FDU3=lambda U: H.res_FDU3(U, q, jnp),
            DUs3=lambda U: H.res_DUstar3(U, q, jnp),
            DU3=lambda U: H.res_DUk(U, q, 3, jnp),
            DU2=lambda U: H.res_DUk(U, q, 2, jnp))[cond]
f = jax.jit(lambda x: LOSS(unitary(x)))
g = jax.jit(jax.grad(lambda x: LOSS(unitary(x))))


def fg(x):
    return float(f(x)), np.asarray(g(x), dtype=float)


rng = np.random.default_rng(seed)
sols, t0 = [], time.time()
stats = dict(product=0, DU=0, DU2=0, oneDU2=0, other=0, notconv=0)
Sw = np.asarray(H.swap_gate(q))
for it in range(nstarts):
    x0 = rng.normal(size=2 * d * d) * rng.choice([0.3, 1.0, 3.0])
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=4000, ftol=1e-30, gtol=1e-14))
    if r.fun > 1e-16:
        r = minimize(fg, r.x, jac=True, method='BFGS', options=dict(maxiter=1500, gtol=1e-13))
    if r.fun > 1e-14:
        stats['notconv'] += 1
        continue
    U = np.asarray(unitary(jnp.asarray(r.x)))
    rep = H.report(U, q) if q == 2 else dict(DU=float(H.res_DU(U, q)), DU2=float(H.res_DUk(U, q, 2)),
                                             DU3=float(H.res_DUk(U, q, 3)), DUs3=float('nan'),
                                             schmidt=np.round(H.schmidt_values(U, q), 4))
    sv = H.schmidt_values(U, q); rank = int((sv > 1e-5).sum())
    flat = bool(np.ptp(sv[sv > 1e-5]) < 1e-4)
    if rank == 1:
        kind = 'product'
    elif rep['DU'] < 1e-10:
        kind = 'DU'
    elif rep['DU2'] < 1e-10:
        kind = 'DU2'
    elif min(float(H.res_DUk_I(U, q, 2)), float(H.res_DUk_I(Sw @ U @ Sw, q, 2))) < 1e-10:
        kind = 'oneDU2'          # DU2 in one light-cone direction only
    else:
        kind = 'other'
    stats[kind] += 1
    sols.append(dict(kind=kind, loss=float(r.fun), rank=rank, flat=flat, DU=rep['DU'], DU2=rep['DU2'],
                     DU3=rep['DU3'], schmidt=sv.tolist(), U_re=U.real.tolist(), U_im=U.imag.tolist()))
    if (it + 1) % max(1, nstarts // 10) == 0:
        print("  [%d/%d, %.0fs] %s" % (it + 1, nstarts, time.time() - t0, stats), flush=True)
print("q=%d condition=%s starts=%d : %s" % (q, cond, nstarts, stats))
ranks = {}
for s in sols:
    key = (s['kind'], s['rank'], s['flat'])
    ranks[key] = ranks.get(key, 0) + 1
print("  (kind, Schmidt rank, flat spectrum) -> count :", ranks)
json.dump(dict(stats=stats, sols=sols), open('search_%s_q%d_seed%d.json' % (cond, q, seed), 'w'))
