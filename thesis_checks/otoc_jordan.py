"""
Exact random-walk structure of the OTOC near the light cone, without the projection on
the maximally chaotic subspace.

Setting.  T_n is the light-cone transfer matrix (LCTM) on n folded sites, C(n,m) = <L_n|T_n^m|R_n>.
Exact properties used (unitarity only):
    T_n (psi x square)  = (T_{n-1} psi) x square            ("right flag")
    <circle|_1 T_n      = T_{n-1} <circle|_1                ("left flag")
For generic chaotic gates T_n has the eigenvalue 1 once and the subleading eigenvalue
z_2 = z_2(n=1) with algebraic multiplicity n and a single Jordan block (Huang, Li, Huse and
Chan, arXiv:2308.16179).  Then, up to terms decaying like |lambda_3|^m,

    C(n,m) = 1 + z_2^m Q_n(m),          Q_n(m) = sum_{k<n} Q_{n,k} binom(m,k).

Result derived in the notes and tested here:

    C(n,m) - 1 = [u^{n-1}]  Bhat(u) a(u)^m ,     a(u) = z_2 + c^{-1}(u/q) = z_2 (1 + alpha_1 u + ...),

where c(v) = sum_i c_i v^i is defined by the Jordan chain e_1, e_2, ... of the LCTM through
<circle|_1 e_k = sum_i c_i e_{k-i} x square^(i-1), and c^{-1} is its compositional inverse.
The OTOC is the distribution function of a random walk with i.i.d. steps whose generating
function is a(u), convolved with a boundary profile Bhat.  The projected theory of the thesis
is the approximation alpha_j = p_j/p_0, bhat = (-q^2/(q^2-1), -1, -1, ...).

Numerics: the invariant subspaces of T_n and of its adjoint for {1, z_2} are built level by
level (the first n vectors are those of T_{n-1} padded by the flag property, the last one comes
from a deflated power iteration); the rest is algebra with (n+1) x (n+1) matrices.

usage: python otoc_jordan.py nmax gate [gate ...]
       gates: eps0.2 eps0.4 eps0.6 haar0 haar1 ... (qubits), q3eps0.3 q3haar0 ... (qutrits)
"""
import sys, time, json
import numpy as np
import otoc_mcs as M
import otoc_q as O


class LCTM2(O.LCTM):
    """general-q LCTM with the adjoint action; LCTM2(U, n) is the qubit case"""

    def __init__(self, U, n, q=2):
        super().__init__(U, q, n)

    def _gate_adj(self, psi, bond_ax, site_ax):
        gH = self.g.conj().T
        d4 = self.q ** 4
        for c in (0, 1):
            ab, asx = 2 * bond_ax + c, 2 * site_ax + c
            psi = np.moveaxis(psi, (asx, ab), (0, 1))          # (outL, outR) = (site, bond)
            sh = psi.shape
            psi = (gH @ psi.reshape(d4, -1)).reshape(sh)        # -> (inL, inR) = (bond, site)
            psi = np.moveaxis(psi, (0, 1), (ab, asx))
        return psi

    def apply_adj(self, w):
        n, q, d2 = self.n, self.q, self.d2
        psi = np.multiply.outer(w.reshape((q ** 4,) * n), self.ci)
        psi = psi.reshape((d2, d2) * (n + 1))
        for j in range(n):
            psi = self._gate_adj(psi, n, j)
        psi = psi.reshape((q ** 4,) * (n + 1))
        return q * np.tensordot(psi, self.sq.conj(), axes=([n], [0])).reshape(-1)


def dense_T1(U, q=2):
    T = LCTM2(U, 1, q)
    return np.array([T.apply(e) for e in np.eye(q ** 4, dtype=complex)]).T


def z2_of(U, q=2):
    """subleading eigenvalue of T_1 and modulus of the next one"""
    ev = np.linalg.eigvals(dense_T1(U, q))
    ev = ev[np.argsort(-np.abs(ev))]
    assert abs(ev[0] - 1) < 1e-10
    return ev[1], abs(ev[2])


def _deflated_power(matvec, V, dim, rng, tol, maxit):
    """dominant eigenvector of the operator compressed to the orthogonal complement of span(V)"""
    x = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    x -= V @ (V.conj().T @ x); x /= np.linalg.norm(x)
    for it in range(1, maxit + 1):
        y = matvec(x)
        hv = V.conj().T @ y
        y2 = y - V @ hv
        hx = np.vdot(x, y2)
        res = np.linalg.norm(y2 - hx * x) / np.linalg.norm(y)
        if res < tol:
            return x, hv, hx, res, it
        x = y2 / np.linalg.norm(y2)
    return x, hv, hx, res, it


def leading_bases(U, nmax, rng, tol=3e-14, maxit=4000, verbose=False, q=2):
    """orthonormal bases QR[n], QL[n] of the invariant subspaces of T_n and T_n^+ for {1, z_2},
    and the compressed matrices A[n] = QR^+ T_n QR (upper triangular by construction)."""
    ci, sq = O.perm_states(q)
    T1 = dense_T1(U, q)
    z2, lam3 = z2_of(U, q)
    w, vr = np.linalg.eig(T1); e1 = vr[:, np.argmin(np.abs(w - z2))]
    w, vl = np.linalg.eig(T1.conj().T); f1 = vl[:, np.argmin(np.abs(w - np.conj(z2)))]
    QR = {1: np.linalg.qr(np.stack([sq, e1], axis=1))[0]}
    QL = {1: np.linalg.qr(np.stack([ci, f1], axis=1))[0]}
    A = {1: QR[1].conj().T @ T1 @ QR[1]}
    info = {1: dict(res=(0.0, 0.0), its=(0, 0))}
    for n in range(2, nmax + 1):
        T = LCTM2(U, n, q); dim = q ** (4 * n)
        VR = np.stack([np.kron(QR[n - 1][:, i], sq) for i in range(n)], axis=1)       # right flag
        VL = np.stack([np.kron(ci, QL[n - 1][:, i]) for i in range(n)], axis=1)       # left flag
        t0 = time.time()
        x, hv, hx, resR, itR = _deflated_power(T.apply, VR, dim, rng, tol, maxit)
        y, _, _, resL, itL = _deflated_power(T.apply_adj, VL, dim, rng, tol, maxit)
        QR[n] = np.concatenate([VR, x[:, None]], axis=1)
        QL[n] = np.concatenate([VL, y[:, None]], axis=1)
        An = np.zeros((n + 1, n + 1), dtype=complex)
        An[:n, :n] = A[n - 1]; An[:n, n] = hv; An[n, n] = hx
        A[n] = An
        info[n] = dict(res=(resR, resL), its=(itR, itL), time=time.time() - t0)
        if verbose:
            print("      level %d: residuals %.0e/%.0e after %d/%d iterations (%.0fs)" % (n, resR, resL, itR, itL, time.time() - t0), flush=True)
    return dict(z2=z2, lam3=lam3, QR=QR, QL=QL, A=A, info=info, q=q)


def boundary_vectors(n, sigma, rho, q=2):
    ci, sq = O.perm_states(q); s_ci, r_sq = O.op_states(sigma, rho, q)
    R = q ** (n / 2) * M.kron_list([sq] * (n - 1) + [r_sq])
    L = q ** (n / 2) * M.kron_list([s_ci] + [ci] * (n - 1))
    return L, R


def poly_coeffs(bases, n, sigma, rho):
    """Q_{n,k} (k = 0..n-1) in the binomial basis, the constant term, and diagnostics"""
    z2, A, QR, QL = bases["z2"], bases["A"][n], bases["QR"][n], bases["QL"][n]
    L, R = boundary_vectors(n, sigma, rho, bases["q"])
    G = QL.conj().T @ QR
    l = L.conj() @ QR
    r = np.linalg.solve(G, QL.conj().T @ R)
    Id = np.eye(n + 1)
    P1 = np.linalg.matrix_power((A - z2 * Id) / (1 - z2), n)       # projector on the eigenvalue 1
    c0 = l @ P1 @ r
    v = (Id - P1) @ r
    out, Nk = [], Id.copy()
    for k in range(n):
        out.append((l @ Nk @ v) / z2 ** k)
        Nk = Nk @ (A - z2 * Id)
    return np.array(out), c0, dict(cond=np.linalg.cond(G), nil=abs(l @ Nk @ v))


def binom(m, k):
    out = np.ones_like(np.asarray(m, dtype=float))
    for i in range(k):
        out = out * (m - i) / (i + 1)
    return out


def comp_sum(d, k, alpha):
    """sum over (j_1..j_k), j_i >= 1, sum = d, of alpha_{j_1}...alpha_{j_k}   (alpha[0] unused)"""
    if k == 0:
        return 1.0 if d == 0 else 0.0
    return sum(alpha[j] * comp_sum(d - j, k - 1, alpha) for j in range(1, d - k + 2))


def walk_coeffs(Qs):
    """From Q_{n,k}: boundary profile bhat_d = Q_{d+1,0}, step ratios alpha_j from Q_{j+1,1},
    and the remaining coefficients (k >= 2) as parameter-free tests of the random-walk structure."""
    nmax = max(Qs)
    bhat = [Qs[n][0] for n in range(1, nmax + 1)]
    alpha = [None]
    tests = []
    for n in range(2, nmax + 1):
        known = sum(bhat[n - 1 - d] * alpha[d] for d in range(1, n - 1))
        alpha.append((Qs[n][1] - known) / bhat[0])
        for k in range(2, n):
            pred = sum(bhat[n - 1 - d] * comp_sum(d, k, alpha) for d in range(k, n))
            tests.append((n, k, Qs[n][k], pred))
    return np.array(bhat), np.array(alpha[1:]), tests


def series_revert(c, order):
    """c = [c_1, c_2, ...] coefficients of y = c(v); returns [v_1, ..., v_order] with v = sum v_j y^j"""
    c = np.concatenate([[0.0], np.asarray(c, dtype=complex), np.zeros(order + 2)])[:order + 1]
    v = np.zeros(order + 1, dtype=complex); v[1] = 1 / c[1]
    for _ in range(order + 2):                                    # fixed point v = (y - sum_{i>=2} c_i v^i)/c_1
        comp = np.zeros(order + 1, dtype=complex); pw = v.copy()
        for i in range(2, order + 1):
            pw = np.convolve(pw, v)[:order + 1]
            comp += c[i] * pw
        vnew = -comp / c[1]; vnew[1] += 1 / c[1]
        v = vnew
    return v[1:]


def contraction_series(bases, n, rng):
    """Jordan chain e_1..e_n of T_n at z_2 and the series c defined by
    <circle|_1 e_k = sum_i c_i e_{k-i} (x) square^(i-1).  Returns (c, a_j = [u^j] c^{-1}(u/q), diagnostics)."""
    z2, A, Qb, q = bases["z2"], bases["A"][n], bases["QR"][n], bases["q"]
    d4 = q ** 4
    ci, sq = O.perm_states(q)
    Id = np.eye(n + 1)
    P1 = np.linalg.matrix_power((A - z2 * Id) / (1 - z2), n)
    x = (Id - P1) @ (rng.normal(size=n + 1) + 1j * rng.normal(size=n + 1))
    chain_big = {}
    for k in range(n, 0, -1):
        chain_big[k] = Qb @ x
        x = (A - z2 * Id) @ x
    e, flag_err = {}, 0.0
    for k in range(1, n + 1):                                     # strip the trailing squares: e_k lives on k sites
        v = chain_big[k].reshape((d4 ** k,) + (d4,) * (n - k))
        for _ in range(n - k):
            v = np.tensordot(v, sq.conj(), axes=([-1], [0]))
        e[k] = v.reshape(-1)
        back = M.kron_list([e[k]] + [sq] * (n - k))
        flag_err = max(flag_err, np.linalg.norm(back - chain_big[k]) / np.linalg.norm(chain_big[k]))
    cs, fit_err = None, 0.0
    for k in range(2, n + 1):                                     # Gamma e_k in the basis e_{k-i} (x) square^(i-1)
        g = np.tensordot(ci.conj(), e[k].reshape(d4, -1), axes=([0], [0]))
        basis = np.stack([M.kron_list([e[k - i]] + [sq] * (i - 1)) for i in range(1, k)], axis=1)
        sol, *_ = np.linalg.lstsq(basis, g, rcond=None)
        fit_err = max(fit_err, np.linalg.norm(basis @ sol - g) / np.linalg.norm(g))
        if cs is not None:
            fit_err = max(fit_err, np.abs(sol[:len(cs)] - cs).max() / np.abs(cs).max())   # same c_i at every level
        cs = sol
    a = series_revert(cs, n - 1) / q ** np.arange(1, n)           # a_j = [u^j] c^{-1}(u/q)
    return cs, a, dict(flag_err=flag_err, fit_err=fit_err)


def asymptotic_otoc(Qn, z2, ms):
    ms = np.asarray(ms, dtype=float)
    return 1 + z2 ** ms * sum(Qn[k] * binom(ms, k) for k in range(len(Qn)))


def exact_otoc(U, n, mmax, sigma, rho, q=2):
    T = LCTM2(U, n, q); L, R = boundary_vectors(n, sigma, rho, q)
    v, out = R.copy(), []
    for m in range(1, mmax + 1):
        v = T.apply(v); out.append((L.conj() @ v).real)
    return np.array(out)


def gate_by_name(name):
    """returns (U, q, sigma, rho)"""
    if name.startswith("q3"):
        rng = np.random.default_rng(3)
        V = O.du_gate_q(3, rng); Wp = O.random_herm(9, rng)
        sigma = np.diag([1.0, -1.0, 0.0]) * np.sqrt(1.5)
        rho = np.zeros((3, 3)); rho[0, 1] = rho[1, 0] = np.sqrt(1.5)
        if name[2:].startswith("eps"):
            return V @ O.expm_h(Wp, float(name[5:])), 3, sigma, rho
        r2 = np.random.default_rng(303)
        return [O.haar_u(9, r2) for _ in range(int(name[6:]) + 1)][-1], 3, sigma, rho
    return _qubit_gate(name), 2, M.Z, M.X


def _qubit_gate(name):
    rng = np.random.default_rng(7)
    V = M.du_gate(0.3, rng); Wp = M.random_herm(rng)
    if name.startswith("eps"):
        return V @ M.expm_h(Wp, float(name[3:]))
    if name.startswith("haar"):
        r2 = np.random.default_rng(101)
        return [M.haar_u(4, r2) for _ in range(int(name[4:]) + 1)][-1]
    raise ValueError(name)


if __name__ == "__main__":
    nmax = int(sys.argv[1])
    names = sys.argv[2:]
    np.set_printoptions(precision=9, linewidth=180)
    for name in names:
        U, q, sigma, rho = gate_by_name(name)
        z = O.z_coeffs(O.B_coeffs(U, q, 60), q); p = O.step_distribution(z, q, 50)
        mu_p = O.vB_D(z, q)[2]
        rng = np.random.default_rng(3)
        t0 = time.time()
        print("=== %s (q = %d): z_1 = %.6f" % (name, q, z[0]), flush=True)
        bases = leading_bases(U, nmax, rng, verbose=True, q=q)
        z2 = bases["z2"].real
        print("    z_2 = %.10f (imag %.0e)   [projected theory: 1 - z_1 = %.10f]   |lambda_3(T_1)| = %.4f" % (z2, abs(bases["z2"].imag), 1 - z[0], bases["lam3"]))
        Qs, rec = {}, {}
        for n in range(1, nmax + 1):
            Qn, c0, dg = poly_coeffs(bases, n, sigma, rho)
            Qs[n] = Qn.real
            # exact OTOC up to well beyond the front (front at m ~ n/mu); capped when one step is expensive
            dim = q ** (4 * n)
            mmax = int(max(3.0 * n / mu_p + 40, 60))
            mmax = min(mmax, 900 if dim < 3e5 else (min(int(2.2 * n / mu_p + 30), 700) if dim < 2e6 else 60))
            ex = exact_otoc(U, n, mmax, sigma, rho, q)
            ms = np.arange(1, mmax + 1)
            asym = asymptotic_otoc(Qs[n], z2, ms)
            proj = np.array([O.otoc_walk(p, q, n, int(m)) for m in ms])
            below = np.where(ex < 0.5)[0]                         # front = last upward crossing of 1/2
            reached = len(below) > 0 and below[-1] + 1 < len(ex)
            ih = int(below[-1] + 1) if reached else len(ex) - 1
            dev = np.abs(ex - asym)
            rec[n] = dict(ms=ms.tolist(), exact=ex.tolist(), asym=asym.tolist(), proj=proj.tolist(), mhalf=int(ms[ih]) if reached else None)
            print("    n=%d: c0-1 = %.0e, |imag Q| = %.0e, cond %.1f, nilpotency %.0e | %s m = %d: |exact - asymptotic| = %.2e, |exact - projected| = %.2e ; at m = %d: %.1e"
                  % (n, abs(c0 - 1), np.abs(Qn.imag).max(), dg["cond"], dg["nil"], "front (C=1/2) at" if reached else "front not reached, last",
                     ms[ih], dev[ih], abs(ex[ih] - proj[ih]), ms[-1], dev[-1]), flush=True)
        bhat, alpha, tests = walk_coeffs(Qs)
        cs, a, dg = contraction_series(bases, nmax, rng)
        print("    boundary profile bhat_d      =", bhat, "  [projected: %.4f, -1, -1, ...]" % (-q * q / (q * q - 1)))
        print("    step ratios alpha_j (OTOC)   =", alpha)
        print("    alpha_j from the chain, a_j/z_2 =", (a / z2).real, "  (flag error %.0e, Toeplitz error %.0e)" % (dg["flag_err"], dg["fit_err"]))
        print("    alpha_j projected, p_j/p_0   =", p[1:nmax] / p[0])
        ratio = alpha[-1] / alpha[-2] if len(alpha) > 1 else 0.0
        tail = alpha[-1] * ratio / (1 - ratio) if 0 < ratio < 1 else 0.0
        print("    normalisation z_2 (1 + sum_j alpha_j) = %.9f truncated at j = %d ; with a geometric tail (ratio %.4f): %.9f"
              % (z2 * (1 + alpha.sum()), len(alpha), ratio, z2 * (1 + alpha.sum() + tail)))
        for (n, k, val, prd) in tests:
            print("    test n=%d k=%d: Q_{n,k} = %+.12e   random-walk prediction %+.12e   relative difference %.1e" % (n, k, val, prd, abs(val - prd) / abs(val)))
        print("    (%.0fs)" % (time.time() - t0), flush=True)
        out = dict(name=name, q=q, z=z[:12].tolist(), z2=z2, lam3=float(bases["lam3"]), Q={n: Qs[n].tolist() for n in Qs}, bhat=bhat.tolist(),
                   alpha=alpha.tolist(), alpha_chain=(a / z2).real.tolist(), c=[complex(x).real for x in cs], alpha_proj=(p[1:nmax] / p[0]).tolist(),
                   tests=[(n, k, float(a_), float(b_)) for n, k, a_, b_ in tests], curves=rec)
        json.dump(out, open("otoc_jordan_%s_n%d.json" % (name, nmax), "w"))
