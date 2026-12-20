"""
General-q version of otoc_mcs.py (same conventions, local dimension q is a parameter).
Used to validate the random-walk formula for qutrits and to compare the exact
subleading eigenvalue of the light-cone transfer matrix with 1 - z_1.
"""
import numpy as np


def haar_u(d, rng):
    a = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / np.sqrt(2)
    Q, R = np.linalg.qr(a)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def expm_h(H, t=1.0):
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * t * w)) @ v.conj().T


def du_gate_q(q, rng):
    """(u1 x u2) . SWAP . diag(random phases) . (v1 x v2): dual unitary for every q"""
    S = np.zeros((q * q, q * q))
    for a in range(q):
        for b in range(q):
            S[a * q + b, b * q + a] = 1
    D = np.diag(np.exp(1j * rng.uniform(0, 2 * np.pi, q * q)))
    return np.kron(haar_u(q, rng), haar_u(q, rng)) @ S @ D @ np.kron(haar_u(q, rng), haar_u(q, rng))


def random_herm(d, rng):
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    H = (a + a.conj().T) / 2
    return H / np.linalg.norm(H, 2)


def perm_states(q):
    I = np.eye(q)
    sq = np.einsum('ab,cd->abcd', I, I).reshape(q ** 4) / q       # (12)(34)
    ci = np.einsum('ad,bc->abcd', I, I).reshape(q ** 4) / q       # (14)(23)
    return ci, sq


def op_states(sigma, rho, q):
    s = np.einsum('da,bc->abcd', sigma, sigma).reshape(q ** 4) / q
    r = np.einsum('ab,cd->abcd', rho, rho).reshape(q ** 4) / q
    return s, r


def B_coeffs(U, q, kmax):
    """B_k = q^{k+1} <sq| A^k |ci>, A built without forming the q^16 folded gate"""
    u = U.reshape(q, q, q, q)                                      # [outL,outR,inL,inR]
    P = np.einsum('abcd,aefg->bcefdg', u, u.conj())                # [b1,c1,b2,c2,d,d']
    A = np.einsum('bcefxy,hijkyx->cfikbehj', P, P) / q ** 2        # [(c1c2c3c4),(b1b2b3b4)]
    A = A.reshape(q ** 4, q ** 4)
    ci, sq = perm_states(q)
    out, v = [], ci.copy()
    for k in range(1, kmax + 1):
        v = A @ v
        out.append((q ** (k + 1) * (sq.conj() @ v)).real)
    return np.array(out)


def z_coeffs(B, q):
    return np.diff(np.concatenate([[1.0], B])) / (q * q - 1)


def step_distribution(z, q, jmax):
    zz = np.concatenate([[0.0], z, np.zeros(jmax + 2)])
    return np.array([1 - zz[1]] + [(q * q * zz[j] - zz[j + 1]) / q ** (2 * j) for j in range(1, jmax + 1)])


def walk_distribution(p, m, nmax):
    pt = np.zeros(nmax + 1); pt[:min(len(p), nmax + 1)] = p[:nmax + 1]
    dist = np.zeros(nmax + 1); dist[0] = 1.0
    base, e = pt.copy(), m
    while e:
        if e & 1:
            dist = np.convolve(dist, base)[:nmax + 1]
        base = np.convolve(base, base)[:nmax + 1]
        e >>= 1
    return dist


def otoc_walk(p, q, n, m):
    d = walk_distribution(p, m, n)
    return 1.0 - d[:n].sum() - d[n - 1] / (q * q - 1)


def vB_D(z, q):
    j = np.arange(1, len(z) + 1)
    w = z / q ** (2.0 * (j - 1))
    mu = w.sum(); var = ((2 * j - 1) * w).sum() - mu ** 2
    vB = (1 - mu) / (1 + mu)
    return vB, var * (1 + vB) ** 3 / 2, mu, var


class LCTM:
    def __init__(self, U, q, n):
        self.q, self.n, self.d2 = q, n, q * q
        self.ci, self.sq = perm_states(q)
        u = U.reshape(q, q, q, q)
        self.g = np.einsum('abcd,efgh->aebfcgdh', u, u.conj()).reshape(q ** 4, q ** 4)

    def _gate(self, psi, bond_ax, site_ax):
        d2 = self.d2
        for c in (0, 1):
            ab, asx = 2 * bond_ax + c, 2 * site_ax + c
            psi = np.moveaxis(psi, (ab, asx), (0, 1))
            sh = psi.shape
            psi = (self.g @ psi.reshape(d2 * d2, -1)).reshape(sh)
            psi = np.moveaxis(psi, (0, 1), (asx, ab))
        return psi

    def apply(self, v):
        n, q, d2 = self.n, self.q, self.d2
        psi = np.multiply.outer(v.reshape((q ** 4,) * n), self.sq).reshape((d2, d2) * (n + 1))
        for j in range(n - 1, -1, -1):
            psi = self._gate(psi, n, j)
        psi = psi.reshape((q ** 4,) * (n + 1))
        return q * np.tensordot(psi, self.ci.conj(), axes=([n], [0])).reshape(-1)


def kron_list(vs):
    out = np.array([1.0 + 0j])
    for v in vs:
        out = np.kron(out, v)
    return out
