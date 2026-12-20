"""
Hayden-Preskill recovery in the random-hopping free-fermion chain of this repository
(H = sum_i J_i (c_i^+ c_{i+1} + h.c.), J_i = u_i^delta, u_i uniform in (0,1), open chain).

Alice's qubit is site 1, Bob's region D is the right part of the chain.  For L_A = 1 the
free-fermion formulas of hp_free_fermions.py reduce to the transmission probability
    P_D(t) = sum_{x in D} |u_{x1}(t)|^2 ,   delta = (1-P_D)(3-P_D),
    I(A:D)  = 2[ln2 - H2((1+sqrt(P_D))/2)]  ~  P_D  for small P_D.
The chiral (sublattice) structure is used so that exponentially small energies are
resolved: H = [[0,M],[M^+,0]] with M bidiagonal, eigenvalues +-sigma_k(M).
"""
import sys, json, time
import numpy as np
from scipy.linalg import svd


def sample_M(L, delta, rng):
    J = rng.uniform(size=L - 1) ** delta          # J[i] couples sites i+1, i+2 (1-based)
    n = L // 2
    M = np.zeros((n, n))
    M[np.arange(n), np.arange(n)] = J[0::2]       # odd site 2a+1 -- even site 2a+2
    M[np.arange(1, n), np.arange(n - 1)] = J[1::2]  # even site 2a+2 -- odd site 2a+3
    return M, J


def decompose(M):
    """M = W diag(s) Z^T.  M^T is *upper* bidiagonal, so LAPACK's gesvd skips the reduction and
    runs the Demmel-Kahan bidiagonal QR directly: singular values down to 1e-30 keep full
    relative accuracy (passing M itself loses everything below ~1e-16)."""
    Z, s, Wt = svd(M.T, lapack_driver='gesvd')
    return Wt.T, s, Z


def transmission(W, s, Z, t, sitesD):
    """P_D(t) for a particle starting on site 1 (sublattice A, index 0); sitesD 1-based"""
    w0 = W[0].conj()
    fA = (W * (np.cos(np.outer(t, s)) * w0)[:, None, :]).sum(-1)            # [t, a]
    gB = (Z * (np.sin(np.outer(t, s)) * w0)[:, None, :]).sum(-1)            # [t, b]  (times -i)
    a = np.array([(x - 1) // 2 for x in sitesD if x % 2 == 1], dtype=int)
    b = np.array([(x - 2) // 2 for x in sitesD if x % 2 == 0], dtype=int)
    return (np.abs(fA[:, a]) ** 2).sum(1) + (np.abs(gB[:, b]) ** 2).sum(1)


def transmission_inf(W, s, Z, sitesD):
    """infinite-time average (all sigma_k distinct and non-zero)"""
    a = np.array([(x - 1) // 2 for x in sitesD if x % 2 == 1], dtype=int)
    b = np.array([(x - 2) // 2 for x in sitesD if x % 2 == 0], dtype=int)
    w = np.abs(W[0]) ** 2
    return 0.5 * (w * ((np.abs(W[a]) ** 2).sum(0) + (np.abs(Z[b]) ** 2).sum(0))).sum()


if __name__ == "__main__":
    rng = np.random.default_rng(12)
    # 0) accuracy of the small singular values: sum ln sigma = sum ln J_odd (det of a bidiagonal matrix)
    M, J = sample_M(512, 3.0, rng); W, s, Z = decompose(M)
    print("accuracy check (L=512, delta=3): sum ln sigma = %.6f, sum ln J_odd = %.6f, smallest sigma = %.3e"
          % (np.log(s).sum(), np.log(J[0::2]).sum(), s.min()))
    s_naive = svd(M, compute_uv=False)
    print("   same matrix without the transpose trick: sum ln sigma = %.3f, smallest sigma = %.3e" % (np.log(np.maximum(s_naive, 1e-300)).sum(), s_naive.min()))
    # 1) brute-force check against exp(-iHt) for a small chain
    L = 12; M, J = sample_M(L, 1.0, rng); W, s, Z = decompose(M)
    H = np.diag(J, 1) + np.diag(J, -1); e, V = np.linalg.eigh(H)
    for t in (0.7, 13.0, 4e3):
        u = (V * np.exp(-1j * e * t)) @ V.conj().T
        D = list(range(L // 2 + 1, L + 1))
        print("  t=%g: P_D chiral %.12f  direct %.12f" % (t, transmission(W, s, Z, np.array([t]), D)[0], (np.abs(u[L // 2:, 0]) ** 2).sum()))
    print("  infinite time: chiral %.10f  diagonal ensemble %.10f"
          % (transmission_inf(W, s, Z, D), ((np.abs(V[0]) ** 2) * (np.abs(V[L // 2:]) ** 2).sum(0)).sum()))

    ndis = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    out = {}
    ts = np.logspace(-0.5, 12, 51)
    for delta in (0.0, 1.0, 3.0):
        for L in (32, 64, 128, 256, 512):
            nd = 1 if delta == 0 else (ndis if L <= 256 else ndis // 2)
            half = list(range(L // 2 + 1, L + 1)); last = [L]
            Pt = np.zeros((nd, len(ts))); Pinf = np.zeros(nd); Plast = np.zeros(nd)
            t0 = time.time()
            for r in range(nd):
                M, J = sample_M(L, delta, rng); W, s, Z = decompose(M)
                Pt[r] = transmission(W, s, Z, ts, half)
                Pinf[r] = transmission_inf(W, s, Z, half)
                Plast[r] = transmission_inf(W, s, Z, last)
            d_inf = ((1 - Pinf) * (3 - Pinf)).mean()
            out["%g_%d" % (delta, L)] = dict(ts=ts.tolist(), Pt_mean=Pt.mean(0).tolist(),
                                              Pt_typ=np.exp(np.log(np.maximum(Pt, 1e-300)).mean(0)).tolist(),
                                              Pinf_mean=float(Pinf.mean()), Pinf_typ=float(np.exp(np.log(Pinf).mean())),
                                              Pinf_err=float(Pinf.std() / np.sqrt(nd)),
                                              Plast_mean=float(Plast.mean()), Plast_typ=float(np.exp(np.log(Plast).mean())),
                                              delta_inf=float(d_inf), nd=nd)
            print("delta=%g L=%4d (%d samples, %.0fs): D=right half: <P_D^inf> = %.3e +- %.1e, typical %.3e, <delta_inf> = %.4f | D=last site: mean %.3e typical %.3e"
                  % (delta, L, nd, time.time() - t0, Pinf.mean(), Pinf.std() / np.sqrt(nd), np.exp(np.log(Pinf).mean()), d_inf,
                     Plast.mean(), np.exp(np.log(Plast).mean())), flush=True)
    json.dump(out, open('hp_disorder.json', 'w'))
