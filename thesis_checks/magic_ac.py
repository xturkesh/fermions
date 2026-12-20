"""
Anticoncentration and nonstabilizerness in solvable qubit brickwork circuits (ring of L qubits,
initial state |0...0>, gates drawn independently at every space-time point).

families
  haar     : Haar-random two-qubit gates
  du       : dual-unitary gates  (u1 x u2) exp(i[pi/4 (XX+YY) + J ZZ]) (u3 x u4)
  du2      : qubit DU2 gates     (u_H x u_H) CZ           (Kagome / CNOT class, v_E = 1/2)
  sheared  : qubit FDU3 gates    (u_H x u_D) CZ           (sheared kicked Ising, v_E = 1/2)
  czgen    : (u x u') CZ with Haar single-qubit u, u'     (same entangling class, not solvable)

observables (averaged over realisations)
  IPR   : 2^L sum_x p(x)^2                         -> 2 for Porter-Thomas
  M2    : stabiliser 2-Renyi entropy  -log2[ sum_P <P>^4 / 2^L ]   -> log2(2^L+3) - 2 for Haar states
  S2    : half-chain Renyi-2 entanglement entropy (bits)

usage: python magic_ac.py L nreal [T]
"""
import sys, json, time
import numpy as np

X = np.array([[0, 1], [1, 0]], dtype=complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1.0 + 0j, -1])
CZ = np.diag([1, 1, 1, -1]).astype(complex)


def expm_h(H, t=1.0):
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * t * w)) @ v.conj().T


def haar(d, rng):
    a = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / np.sqrt(2)
    Q, R = np.linalg.qr(a)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


Rz = lambda a: np.diag([np.exp(-0.5j * a), np.exp(0.5j * a)])
RY90 = expm_h(Y, -np.pi / 4)


def u_H(rng):
    return Rz(rng.uniform(0, 2 * np.pi)) @ RY90 @ Rz(rng.uniform(0, 2 * np.pi))


def gate(family, rng):
    if family == 'haar':
        return haar(4, rng)
    if family == 'du':
        core = expm_h(np.pi / 4 * (np.kron(X, X) + np.kron(Y, Y)) + rng.uniform(0, np.pi / 2) * np.kron(Z, Z))
        return np.kron(haar(2, rng), haar(2, rng)) @ core @ np.kron(haar(2, rng), haar(2, rng))
    if family == 'du2':
        return np.kron(u_H(rng), u_H(rng)) @ CZ
    if family == 'sheared':
        return np.kron(u_H(rng), Rz(rng.uniform(0, 2 * np.pi))) @ CZ
    if family == 'czgen':
        return np.kron(haar(2, rng), haar(2, rng)) @ CZ
    raise ValueError(family)


def layer(psi, L, parity, family, rng):
    for i in range(parity, L, 2):
        j = (i + 1) % L
        g = gate(family, rng).reshape(2, 2, 2, 2)
        psi = np.moveaxis(np.tensordot(g, psi, axes=([2, 3], [i, j])), (0, 1), (i, j))
    return psi


def fwht(a):
    """Walsh-Hadamard transform along the last axis (length 2^n), in place"""
    n = a.shape[-1]
    h = 1
    while h < n:
        b = a.reshape(a.shape[:-1] + (n // (2 * h), 2, h))
        x = b[..., 0, :] + b[..., 1, :]
        y = b[..., 0, :] - b[..., 1, :]
        b[..., 0, :] = x; b[..., 1, :] = y
        h *= 2
    return a


def stab_renyi2(psi, L, chunk=1024):
    v = psi.reshape(-1); D = v.size
    xs = np.arange(D)
    tot = 0.0
    for a0 in range(0, D, chunk):
        a = np.arange(a0, min(D, a0 + chunk))
        C = np.conj(v)[None, :] * v[np.bitwise_xor.outer(a, xs)]
        Wt = fwht(C)
        tot += (np.abs(Wt) ** 4).sum()
    return -np.log2(tot / D)


def observables(psi, L, do_magic=True):
    v = psi.reshape(-1); D = v.size
    p = np.abs(v) ** 2
    ipr = D * (p ** 2).sum()
    M = psi.reshape(2 ** (L // 2), -1)
    s = np.linalg.svd(M, compute_uv=False) ** 2
    S2 = -np.log2((s ** 2).sum())
    M2 = stab_renyi2(psi, L) if do_magic else np.nan
    return ipr, M2, S2


if __name__ == "__main__":
    L = int(sys.argv[1]); nreal = int(sys.argv[2]); T = int(sys.argv[3]) if len(sys.argv) > 3 else 2 * L
    do_magic = L <= 12
    rng = np.random.default_rng(100 + L)
    # sanity: Haar state values
    v = rng.normal(size=2 ** L) + 1j * rng.normal(size=2 ** L); v /= np.linalg.norm(v)
    ipr, M2, S2 = observables(v.reshape((2,) * L), L, do_magic)
    print("L=%d  Haar-random state: IPR=%.3f (PT: %.3f)  M2=%.4f (Haar: %.4f)  S2=%.3f" % (L, ipr, 2 * 2 ** L / (2 ** L + 1), M2, np.log2(2 ** L + 3) - 2, S2), flush=True)
    out = {}
    for family in ('haar', 'du', 'du2', 'sheared', 'czgen'):
        acc = np.zeros((nreal, T + 1, 3)); t0 = time.time()
        for r in range(nreal):
            psi = np.zeros((2,) * L, dtype=complex); psi[(0,) * L] = 1
            acc[r, 0] = observables(psi, L, do_magic)
            for t in range(1, T + 1):
                psi = layer(psi, L, (t - 1) % 2, family, rng)
                acc[r, t] = observables(psi, L, do_magic)
        m = acc.mean(0); e = acc.std(0) / np.sqrt(nreal)
        out[family] = dict(mean=m.tolist(), err=e.tolist())
        tt = [1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24]
        print("%-8s (%.0fs)\n   t:    %s\n   IPR:  %s\n   M2:   %s\n   S2:   %s" % (
            family, time.time() - t0, " ".join("%7d" % t for t in tt if t <= T),
            " ".join("%7.3f" % m[t, 0] for t in tt if t <= T), " ".join("%7.3f" % m[t, 1] for t in tt if t <= T),
            " ".join("%7.3f" % m[t, 2] for t in tt if t <= T)), flush=True)
    json.dump(out, open('magic_ac_L%d.json' % L, 'w'))
