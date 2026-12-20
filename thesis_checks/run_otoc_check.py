"""Run the Chapter-2 checks: (ii) random-walk formula vs matrix powers of the
projected LCTM, (iii) projected theory vs the exact OTOC of the dense Floquet circuit."""
import numpy as np, time, json, sys
from otoc_mcs import *

rng = np.random.default_rng(7)
V = du_gate(0.3, rng)
Wp = random_herm(rng)
sigma, rho = Z, X
ci, sq = perm_states()
s_ci, r_sq = op_states(sigma, rho)

out = {}
for eps in (0.2, 0.4, 0.6):
    U = V @ expm_h(Wp, eps)
    B = B_coeffs(U, 400); z = z_coeffs(B)
    p = step_distribution(z, 300)
    vB, D, mu, var = vB_D_exact(z)
    (v1, D1), (v2, D2) = vB_D_thesis(z)
    print("\n=== eps = %.2f   z1 = %.5f  z2 = %.5f  sum_k z_k = %.6f  min p_j = %.2e  sum p_j = %.12f"
          % (eps, z[0], z[1], z.sum(), p.min(), p.sum()))
    print("    exact (all steps): v_B = %.5f  D = %.5f | thesis 1-step: %.5f %.5f | thesis 2-step: %.5f %.5f"
          % (vB, D, v1, D1, v2, D2))
    # (ii) walk formula vs brute-force matrix power of the projected LCTM
    err = 0.0
    for n in (1, 2, 5, 20, 60):
        for m in (1, 7, 50, 400, 3000):
            err = max(err, abs(otoc_walk(p, n, m) - otoc_projected_matrix(z, n, m)))
    print("    max |walk formula - <L|T_proj^m|R>| = %.2e" % err)
    # (iii) exact OTOC for n<=nmax
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    res = {}
    for n in range(1, nmax + 1):
        M = int(min(2500, 4.0 * n / mu + 60))
        T = LCTM(U, n)
        v = q ** (n / 2) * kron_list([sq] * (n - 1) + [r_sq])
        L = q ** (n / 2) * kron_list([s_ci] + [ci] * (n - 1))
        t0 = time.time(); ex = []
        for m in range(1, M + 1):
            v = T.apply(v); ex.append((L.conj() @ v).real)
        ex = np.array(ex)
        pr = np.array([otoc_walk(p, n, m) for m in range(1, M + 1)])
        res[n] = (ex, pr)
        i_half_ex = np.argmax(ex > 0.5) + 1; i_half_pr = np.argmax(pr > 0.5) + 1
        print("    n=%d  M=%d (%.0fs): max|exact-projected| = %.4f ; m at C=1/2: exact %d, projected %d ; C(m=M): %.4f vs %.4f"
              % (n, M, time.time() - t0, np.abs(ex - pr).max(), i_half_ex, i_half_pr, ex[-1], pr[-1]))
    out[eps] = dict(z=z[:40].tolist(), vB=vB, D=D, res={n: [a.tolist(), b.tolist()] for n, (a, b) in res.items()})
json.dump(out, open('otoc_check_results.json', 'w'))
