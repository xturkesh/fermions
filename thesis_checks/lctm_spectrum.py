"""Exact subleading eigenvalue of the light-cone transfer matrix T_n (q=2) versus the
prediction 1 - z_1 of the MCS-projected theory, as a function of the perturbation strength."""
import numpy as np, time
from scipy.sparse.linalg import LinearOperator, eigs
import otoc_mcs as M

rng = np.random.default_rng(7)
V = M.du_gate(0.3, rng); Wp = M.random_herm(rng)
print("%5s %9s %10s | n=2: %-22s | n=3: %-22s | n=4: %s" % ("eps", "z1", "1-z1", "lambda_1 (cluster of 2)", "lambda_1 (cluster of 3)", "lambda_1 (Arnoldi)"))
for eps in (0.1, 0.2, 0.4, 0.6):
    U = V @ M.expm_h(Wp, eps)
    z = M.z_coeffs(M.B_coeffs(U, 3))
    row = []
    for n in (2, 3, 4):
        T = M.LCTM(U, n); dim = 16 ** n
        if n == 2:
            Tm = np.zeros((dim, dim), dtype=complex)
            e = np.zeros(dim, dtype=complex)
            for i in range(dim):
                e[i] = 1; Tm[:, i] = T.apply(e); e[i] = 0
            ev = np.linalg.eigvals(Tm)
        else:
            ev = eigs(LinearOperator((dim, dim), matvec=T.apply, dtype=complex), k=n + 3, which='LM', tol=1e-8, ncv=30, maxiter=4000)[0]
        ev = ev[np.argsort(-np.abs(ev))]
        clus = ev[1:1 + n]                                   # the n eigenvalues below the trivial one
        row.append("%.6f (spread %.1e, next |ev| %.4f)" % (np.abs(clus).mean(), np.ptp(np.abs(clus)), np.abs(ev[1 + n]) if len(ev) > 1 + n else np.nan))
    print("%5.2f %9.6f %10.6f | %s | %s | %s" % (eps, z[0], 1 - z[0], row[0], row[1], row[2]), flush=True)
