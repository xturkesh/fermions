"""Core numerics for the CB conjecture.

F(psi)  = 2^{-n} sum_P |<psi|P|psi>|^4          (psi on n qubits, any norm)
G(Y)    = F(vec Y)                               (Y a D x D matrix, D = 2^m)
g(lam)  = F(lam^downarrow) as a vector on m qubits = ordered CB value
"""
import numpy as np


def fwht(a, axis=-1):
    """Unnormalized Walsh-Hadamard transform along the given axis (length power of 2)."""
    a = np.moveaxis(np.array(a, copy=True), axis, -1)
    n = a.shape[-1]
    h = 1
    while h < n:
        a = a.reshape(a.shape[:-1] + (n // (2 * h), 2, h))
        x = a[..., 0, :] + a[..., 1, :]
        y = a[..., 0, :] - a[..., 1, :]
        a = np.stack([x, y], axis=-2).reshape(a.shape[:-3] + (n,))
        h *= 2
    return np.moveaxis(a, -1, axis)


_xor_cache = {}


def xor_table(N):
    if N not in _xor_cache:
        idx = np.arange(N)
        _xor_cache[N] = idx[:, None] ^ idx[None, :]
    return _xor_cache[N]


def pauli_corr(psi):
    """c[h, xi] = <psi| Z^xi X^h |psi> = sum_x (-1)^{xi.x} conj(psi(x)) psi(x+h)."""
    N = psi.shape[0]
    xt = xor_table(N)
    M = np.conj(psi)[None, :] * psi[xt]  # M[h, x] = conj(psi(x)) psi(x^h)
    return fwht(M, axis=1)


def F(psi):
    psi = np.asarray(psi)
    N = psi.shape[0]
    c = pauli_corr(psi)
    return float(np.sum(np.abs(c) ** 4) / N)


def F_grad(psi):
    """Returns F and dF/d conj(psi) (so that dF = 2 Re <grad, dpsi>)."""
    psi = np.asarray(psi)
    N = psi.shape[0]
    xt = xor_table(N)
    c = pauli_corr(psi)
    val = float(np.sum(np.abs(c) ** 4) / N)
    w = (np.abs(c) ** 2) * np.conj(c)
    wh = fwht(w, axis=1)  # wh[h, x] = sum_xi w(h,xi) (-1)^{xi.x}
    grad = 4.0 / N * np.sum(psi[xt] * wh, axis=0)
    return val, grad


def G(Y):
    return F(np.asarray(Y).reshape(-1))


def G_grad(Y):
    """Returns G(Y) and the matrix gradient Gr with dG = 2 Re Tr(Gr^dagger dY).
    For Hermitian Y, Gr is Hermitian and dG = 2 Tr(Gr dY) for Hermitian dY."""
    D = Y.shape[0]
    val, gr = F_grad(np.asarray(Y).reshape(-1))
    return val, gr.reshape(D, D)


def g_cb(lam, D=None):
    lam = np.sort(np.abs(np.asarray(lam, dtype=float)))[::-1]
    if D is None:
        D = 1
        while D < len(lam):
            D *= 2
    v = np.zeros(D)
    v[: len(lam)] = lam
    return F(v)


def T8(fs):
    """Multilinear cube form T(f_omega), omega in F_2^3 indexed 0..7 (bit0=omega1,...),
    with conjugation on odd-weight vertices:
      T = sum_{x,h,k,l} prod_omega C^{|omega|} f_omega(x + omega.(h,k,l)).
    Computed via Fourier: sum over l handled as correlation.
    fs: list of 8 vectors of length N."""
    N = fs[0].shape[0]
    xt = xor_table(N)

    def cj(f, w):
        return np.conj(f) if bin(w).count("1") % 2 else f

    # pair along direction h (bit0): a_{w'}[h, x] = f_{w'0}(x) f_{w'1}(x+h) with conj
    A = []
    for wp in range(4):
        w0 = wp << 1
        w1 = (wp << 1) | 1
        A.append(cj(fs[w0], w0)[None, :] * cj(fs[w1], w1)[xt])  # [h, x]
    # for fixed h: sum_{x,k,l} A0(x) A1(x+k) A2(x+l) A3(x+k+l)
    # = (1/N) sum_xi hatA0 hatA1 hatA2 hatA3  (WHT is real-character so no conj needed)
    Ah = [fwht(a, axis=1) for a in A]
    return np.sum(Ah[0] * Ah[1] * Ah[2] * Ah[3]) / N


def rand_unitary(D, rng, real=False):
    if real:
        Z = rng.standard_normal((D, D))
    else:
        Z = rng.standard_normal((D, D)) + 1j * rng.standard_normal((D, D))
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    return Q * (d / np.abs(d))


def fw_ascent(lam, D, rng=None, U0=None, iters=2000, tol=1e-13, real=False, verbose=False):
    """Frank-Wolfe / alignment ascent for max_U G(U diag(lam) U^dagger).
    lam sorted decreasing (padded with zeros to D)."""
    lam = np.sort(np.asarray(lam, dtype=float))[::-1]
    l = np.zeros(D)
    l[: len(lam)] = lam
    if U0 is None:
        U0 = rand_unitary(D, rng, real=real)
    U = U0
    Y = (U * l) @ U.conj().T
    val = G(Y)
    for it in range(iters):
        _, Gr = G_grad(Y)
        Gr = (Gr + Gr.conj().T) / 2
        w, V = np.linalg.eigh(Gr)
        V = V[:, ::-1]
        Ynew = (V * l) @ V.conj().T
        vnew = G(Ynew)
        if verbose and it % 50 == 0:
            print(it, vnew)
        if vnew - val < tol * max(1.0, abs(val)):
            Y, val, U = Ynew, vnew, V
            break
        Y, val, U = Ynew, vnew, V
    return val, Y, U


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    # sanity: stabilizer state
    psi = np.ones(8) / np.sqrt(8)
    print("F(|+++>) =", F(psi))
    lam = np.array([0.8, 0.5, 0.3, 0.1])
    lam /= np.linalg.norm(lam)
    print("g(lam) =", g_cb(lam), " G(diag) =", G(np.diag(lam)))
    v = rng.standard_normal(8) + 1j * rng.standard_normal(8)
    print("T8 vs F:", T8([v] * 8).real, F(v))
    # gradient check
    val, gr = F_grad(v)
    dv = rng.standard_normal(8) + 1j * rng.standard_normal(8)
    eps = 1e-6
    print("grad check:", (F(v + eps * dv) - F(v - eps * dv)) / (2 * eps), 2 * np.real(np.vdot(gr, dv)))
