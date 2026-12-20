"""Chapter 2, qutrits: exact OTOC of the dense Floquet circuit (LCTM, n<=3) versus the
all-orders random-walk formula of the MCS-projected theory."""
import numpy as np, time, json
import otoc_q as O

q = 3
rng = np.random.default_rng(3)
V = O.du_gate_q(q, rng)
Wp = O.random_herm(q * q, rng)
sigma = np.diag([1.0, -1.0, 0.0]) * np.sqrt(1.5)
rho = np.zeros((3, 3)); rho[0, 1] = rho[1, 0] = np.sqrt(1.5)
ci, sq = O.perm_states(q)
s_ci, r_sq = O.op_states(sigma, rho, q)
out = {}
for eps in (0.3, 0.6):
    U = V @ O.expm_h(Wp, eps)
    z = O.z_coeffs(O.B_coeffs(U, q, 300), q)
    p = O.step_distribution(z, q, 200)
    vB, D, mu, var = O.vB_D(z, q)
    v1 = (1 - z[0]) / (1 + z[0])
    print("\n=== q=3 eps=%.2f: z1=%.5f z2=%.5f  min p_j=%.1e | v_B all steps %.5f (1-step %.5f)  D %.5f (1-step %.5f)"
          % (eps, z[0], z[1], p.min(), vB, v1, D, v1 * (1 - v1 ** 2)), flush=True)
    res = {}
    for n in (1, 2, 3):
        M = int(min(700, 4.0 * n / mu + 40))
        T = O.LCTM(U, q, n)
        v = q ** (n / 2) * O.kron_list([sq] * (n - 1) + [r_sq])
        L = q ** (n / 2) * O.kron_list([s_ci] + [ci] * (n - 1))
        t0 = time.time(); ex = []
        for m in range(1, M + 1):
            v = T.apply(v); ex.append((L.conj() @ v).real)
        ex = np.array(ex)
        pr = np.array([O.otoc_walk(p, q, n, m) for m in range(1, M + 1)])
        p1 = np.array([1 - z[0], z[0]])
        c1 = np.array([O.otoc_walk(p1, q, n, m) for m in range(1, M + 1)])
        s = M // 10
        hc = lambda c: (lambda i: i + (0.5 - c[i - 1]) / (c[i] - c[i - 1]) + 1)(s + np.argmax(c[s:] > 0.5))
        print("    n=%d M=%d (%.0fs): max|exact-projected| for m>M/10 = %.4f ; m_1/2: exact %.1f, all steps %.1f, 1-step %.1f"
              % (n, M, time.time() - t0, np.abs(ex - pr)[s:].max(), hc(ex), hc(pr), hc(c1)), flush=True)
        res[n] = [ex.tolist(), pr.tolist()]
    out[eps] = dict(z=z[:40].tolist(), vB=vB, D=D, res=res)
json.dump(out, open('otoc_check_q3.json', 'w'))
