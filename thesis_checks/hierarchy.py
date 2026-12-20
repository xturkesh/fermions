"""
Solvability conditions of the (full) dual-unitary hierarchy written as
operator maps (no folded tensors), valid for any local dimension q.

Notation: K(s)  = tr_2[U (s x 1/q) U^+]      "left in -> left out" channel
          D(s)  = tr(s) 1/q                   completely depolarising channel
          A(X)  = U (X x 1/q) U^+             one-site -> two-site isometry

  DU      : K = D   (for U and S U S)
  DU2-I   : (1 x (K-D)) A = 0                               eq. (4.1) left
  DUk-I   : (1^{k-1} x (K-D)) A_{k-1,k} ... A_{1,2} = 0      eq. (4.9) left
  DU*3-I  : (1 x 1 x K) U_23 (U_12 x (K-D)_3) (1 x A_23) = 0   eq. (7.2)
The "-II" versions are the same maps for the mirrored gate S U S; DU*3 is in
addition imposed on U^T and S U^T S (thesis, below eq. (7.2)).

Every function returns the squared Frobenius norm of the map, summed over a
basis (or a random sample) of input operators.  `xp` is numpy or jax.numpy.
"""
import numpy as np


def swap_gate(q, xp=np):
    S = np.zeros((q * q, q * q))
    for a in range(q):
        for b in range(q):
            S[a * q + b, b * q + a] = 1
    return xp.asarray(S)


def K_super(U, q, xp=np):
    """Ksup[a,a',c,c'] : K(s)_{aa'} = sum Ksup[a,a',c,c'] s_{cc'}"""
    u = U.reshape(q, q, q, q)
    return xp.einsum('ascb,dseb->adce', u, xp.conj(u)) / q


def KmD_super(U, q, xp=np):
    eye = xp.eye(q)
    return K_super(U, q, xp) - xp.einsum('ad,ce->adce', eye, eye) / q


def chan_last(rho, sup, q, nsite):
    """apply a one-site superoperator on the last site of a batch of nsite-site operators"""
    xp = np_or_jnp(rho)
    b = rho.shape[0]; D = q ** (nsite - 1)
    r = rho.reshape(b, D, q, D, q).transpose(0, 1, 3, 2, 4).reshape(b, D, D, q * q)
    out = xp.matmul(r, sup.reshape(q * q, q * q).T)              # sum_{ce} sup[ad,ce] r[..,ce]
    return out.reshape(b, D, D, q, q).transpose(0, 1, 3, 2, 4).reshape(b, D * q, D * q)


def np_or_jnp(x):
    if type(x).__module__.startswith('numpy'):
        return np
    import jax.numpy as jnp
    return jnp


def conj_by(rho, V, xp):
    return xp.matmul(xp.matmul(V, rho), xp.conj(V).T)


def extend(rho, q, xp):
    """rho -> rho x 1/q"""
    b, d, _ = rho.shape
    out = xp.einsum('bij,kl->bikjl', rho, xp.eye(q) / q)
    return out.reshape(b, d * q, d * q)


def basis_ops(d, xp=np, sample=None, rng=None):
    if sample is None:
        E = np.zeros((d * d, d, d), dtype=complex)
        for i in range(d):
            for j in range(d):
                E[i * d + j, i, j] = 1
        return xp.asarray(E)
    X = (rng.normal(size=(sample, d, d)) + 1j * rng.normal(size=(sample, d, d))) / np.sqrt(2)
    return xp.asarray(X / d)


def res_DU(U, q, xp=np):
    S = swap_gate(q, xp)
    r1 = KmD_super(U, q, xp); r2 = KmD_super(S @ U @ S, q, xp)
    return xp.sum(xp.abs(r1) ** 2) + xp.sum(xp.abs(r2) ** 2)


def res_DUk_I(U, q, k, xp=np, ops=None):
    """chain of k-1 isometries followed by (K-D) on the last site"""
    rho = basis_ops(q, xp) if ops is None else ops
    I = xp.eye(q)
    for j in range(1, k):                      # rho lives on j sites -> j+1 sites
        rho = extend(rho, q, xp)
        V = xp.kron(xp.eye(q ** (j - 1)), U)
        rho = conj_by(rho, V, xp)
    rho = chan_last(rho, KmD_super(U, q, xp), q, k)
    return xp.sum(xp.abs(rho) ** 2)


def res_DUstar3_I(U, q, xp=np, ops=None):
    rho = basis_ops(q * q, xp) if ops is None else ops        # operators on sites (1,2)
    I = xp.eye(q)
    U12 = xp.kron(U, I); U23 = xp.kron(I, U)
    rho = conj_by(extend(rho, q, xp), U23, xp)                # (1 x A_23)
    rho = chan_last(rho, KmD_super(U, q, xp), q, 3)           # (K-D) on site 3
    rho = conj_by(rho, U12, xp)                               # left gate
    rho = conj_by(rho, U23, xp)                               # top gate
    rho = chan_last(rho, K_super(U, q, xp), q, 3)             # top-right gate
    return xp.sum(xp.abs(rho) ** 2)


def versions(U, q, xp=np):
    S = swap_gate(q, xp)
    return dict(U=U, SUS=S @ U @ S, UT=U.T, SUTS=S @ U.T @ S)


def res_DUk(U, q, k, xp=np):
    v = versions(U, q, xp)
    return res_DUk_I(v['U'], q, k, xp) + res_DUk_I(v['SUS'], q, k, xp)


def res_DUstar3(U, q, xp=np):
    v = versions(U, q, xp)
    return sum(res_DUstar3_I(v[n], q, xp) for n in ('U', 'SUS', 'UT', 'SUTS'))


def res_FDU3(U, q, xp=np):
    return res_DUk(U, q, 3, xp) + res_DUstar3(U, q, xp)


def schmidt_values(U, q):
    """operator Schmidt values, normalised so that sum lambda^2 = q^2"""
    M = U.reshape(q, q, q, q).transpose(0, 2, 1, 3).reshape(q * q, q * q)
    return np.linalg.svd(M, compute_uv=False)


def report(U, q):
    return dict(DU=float(res_DU(U, q)), DU2=float(res_DUk(U, q, 2)), DU3=float(res_DUk(U, q, 3)),
                DUs3=float(res_DUstar3(U, q)), schmidt=np.round(schmidt_values(U, q), 4))


def res_DUstark_I(U, q, k, xp=np, ops=None):
    """DU*k-I, eq. (7.15): the DU*3 diamond followed by k-3 further isometries up the right-moving staircase"""
    rho = basis_ops(q * q, xp) if ops is None else ops        # operators on sites (1,2)
    I = xp.eye(q)
    U12 = xp.kron(U, I); U23 = xp.kron(I, U)
    rho = conj_by(extend(rho, q, xp), U23, xp)
    rho = chan_last(rho, KmD_super(U, q, xp), q, 3)
    rho = conj_by(rho, U12, xp)
    rho = conj_by(rho, U23, xp)
    for j in range(3, k):                                     # rho on j sites -> j+1 sites
        rho = extend(rho, q, xp)
        rho = conj_by(rho, xp.kron(xp.eye(q ** (j - 1)), U), xp)
    rho = chan_last(rho, K_super(U, q, xp), q, k)
    return xp.sum(xp.abs(rho) ** 2)


def res_DUstark(U, q, k, xp=np):
    v = versions(U, q, xp)
    return {n: float(res_DUstark_I(v[n], q, k, xp)) for n in ('U', 'SUS', 'UT', 'SUTS')}
