"""
Chapter 2 of Rampp's thesis: OTOC in weakly perturbed dual-unitary circuits.

The thesis projects the light-cone transfer matrix (LCTM) T_n onto the
"maximally chaotic subspace" (MCS) and evaluates the resulting path integral
only in a 1-step / 2-step truncation (App. A.2.4: "unknown combinatorial
factor").  Here:

  (i)   we build T_n exactly (folded 2-replica gate, q=2) and check the matrix
        elements (2.22) of the projected LCTM numerically;
  (ii)  we show that the projected OTOC is *exactly* the distribution function
        of a random walk with i.i.d. steps,
            C^+(n,m) = P(S_m >= n) - P(S_m = n-1)/(q^2-1),
            P(X=0) = 1-z_1,  P(X=j) = (q^2 z_j - z_{j+1})/q^{2j},
        which gives closed forms for v_B and D to all orders in the step size;
  (iii) we compare with the exact, unprojected OTOC <L|T_n^m|R> of the dense
        Floquet circuit, which the thesis never does.
"""
import numpy as np

q = 2
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def haar_u(d, rng):
    a = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / np.sqrt(2)
    Q, R = np.linalg.qr(a)
    return Q * (np.diag(R) / np.abs(np.diag(R)))


def expm_h(H, t=1.0):
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * t * w)) @ v.conj().T


def du_gate(Jz, rng):
    """generic dual-unitary two-qubit gate, eq. (1.35)"""
    core = expm_h(np.pi / 4 * (np.kron(X, X) + np.kron(Y, Y)) + Jz * np.kron(Z, Z))
    return np.kron(haar_u(2, rng), haar_u(2, rng)) @ core @ np.kron(haar_u(2, rng), haar_u(2, rng))


def random_herm(rng):
    a = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    H = (a + a.conj().T) / 2
    return H / np.linalg.norm(H, 2)


# ---------------------------------------------------------------- folded objects
# replica order (1,2,3,4) = (U, U*, U, U*).  Time-0 end pairs (12)(34) ["square"],
# time-t end pairs (14)(23) ["circle"]; both normalised to unit norm.
def perm_states():
    sq = np.einsum('ab,cd->abcd', I2, I2).reshape(16) / q       # (12)(34)
    ci = np.einsum('ad,bc->abcd', I2, I2).reshape(16) / q       # (14)(23)
    return ci, sq


def op_states(sigma, rho):
    """sigma inserted in the circle pairing, rho in the square pairing"""
    s = np.einsum('da,bc->abcd', sigma, sigma).reshape(16) / q   # sigma_{r4 r1} sigma_{r2 r3}
    r = np.einsum('ab,cd->abcd', rho, rho).reshape(16) / q       # rho_{r1 r2} rho_{r3 r4}
    return s, r


def folded(U):
    """W[TL,TR,BL,BR], each index 16-dimensional"""
    u = U.reshape(2, 2, 2, 2)  # [outL,outR,inL,inR]
    W = np.einsum('abcd,efgh,ijkl,mnop->aeimbfjncgkodhlp', u, u.conj(), u, u.conj())
    return W.reshape(16, 16, 16, 16)


class LCTM:
    """T_n of eq. (2.1): row of n folded gates along the up-right diagonal,
    circle on the TR leg of gate 1, square on the BL leg of gate n, times q.
    Maps the BR legs (input) to the TL legs (output)."""

    def __init__(self, U, n):
        self.n = n
        self.ci, self.sq = perm_states()
        u = U.reshape(2, 2, 2, 2)
        # one-copy folded gate (U x U*) as a matrix [(outL pair),(outR pair)] <- [(inL pair),(inR pair)]
        self.g = np.einsum('abcd,efgh->aebfcgdh', u, u.conj()).reshape(16, 16)

    def _gate(self, psi, bond_ax, site_ax):
        """apply W on (inL=bond, inR=site) -> (outL=site, outR=bond).
        psi has every leg split into two 4-dim 'copy' indices: leg k -> axes (2k, 2k+1)."""
        for c in (0, 1):
            ab, asx = 2 * bond_ax + c, 2 * site_ax + c
            psi = np.moveaxis(psi, (ab, asx), (0, 1))
            sh = psi.shape
            psi = (self.g @ psi.reshape(16, -1)).reshape(sh)
            # outputs: index0 = outL -> site, index1 = outR -> bond
            psi = np.moveaxis(psi, (0, 1), (asx, ab))
        return psi

    def apply(self, v):
        n = self.n
        psi = np.multiply.outer(v.reshape((16,) * n), self.sq)        # legs: sites 0..n-1, bond n
        psi = psi.reshape((4, 4) * (n + 1))
        for j in range(n - 1, -1, -1):
            psi = self._gate(psi, n, j)
        psi = psi.reshape((16,) * (n + 1))
        return q * np.tensordot(psi, self.ci.conj(), axes=([n], [0])).reshape(-1)


def kron_list(vs):
    out = np.array([1.0 + 0j])
    for v in vs:
        out = np.kron(out, v)
    return out


def mcs_vectors(n):
    ci, sq = perm_states()
    raw = [kron_list([ci] * k + [sq] * (n - k)) for k in range(n + 1)]
    orth = [raw[0]] + [(q * raw[k] - raw[k - 1]) / np.sqrt(q * q - 1) for k in range(1, n + 1)]
    return raw, orth


def B_coeffs(U, kmax):
    """B_k = q^{k+1} <sq| A^k |ci>,  A[BL,TR] = sum sq[TL] W[TL,TR,BL,BR] ci[BR]"""
    ci, sq = perm_states()
    W = folded(U)
    A = np.einsum('a,abcd,d->cb', sq.conj(), W, ci)
    out, v = [], ci.copy()
    for k in range(1, kmax + 1):
        v = A @ v
        out.append((q ** (k + 1) * (sq.conj() @ v)).real)
    return np.array(out)


def z_coeffs(B):
    Bext = np.concatenate([[1.0], B])
    return np.diff(Bext) / (q * q - 1)


def projected_T(z, n):
    """eq. (2.22) in the orthonormal MCS basis"""
    T = np.zeros((n + 1, n + 1))
    zz = np.concatenate([[0.0], z, np.zeros(n + 2)])           # zz[k] = z_k
    T[0, 0] = 1.0
    for k in range(1, n + 1):
        T[0, k] = np.sqrt(q * q - 1) * zz[k] / q ** (k - 1)
        T[k, k] = 1 - zz[1]
        for l in range(1, k):
            T[l, k] = (q * q * zz[k - l] - zz[k - l + 1]) / q ** (k - l)
    return T


def step_distribution(z, jmax):
    """p_0 = 1-z_1, p_j = (q^2 z_j - z_{j+1})/q^{2j}"""
    zz = np.concatenate([[0.0], z, np.zeros(jmax + 2)])
    p = np.array([1 - zz[1]] + [(q * q * zz[j] - zz[j + 1]) / q ** (2 * j) for j in range(1, jmax + 1)])
    return p


def otoc_projected_matrix(z, n, m):
    """<L|T_proj^m|R^+> by brute force, overlaps (2.11)"""
    T = projected_T(z, n)
    L = np.zeros(n + 1); R = np.zeros(n + 1)
    L[0] = q ** (-n / 2); L[1] = -q ** (-n / 2) / np.sqrt(q * q - 1)
    R[n] = q / (q ** (n / 2) * np.sqrt(q * q - 1))
    return L @ np.linalg.matrix_power(T, m) @ R


def walk_distribution(p, m, nmax):
    """distribution of S_m truncated to 0..nmax (exact for those entries)"""
    pt = np.zeros(nmax + 1); pt[:min(len(p), nmax + 1)] = p[:nmax + 1]
    dist = np.zeros(nmax + 1); dist[0] = 1.0
    base, e = pt.copy(), m
    while e:
        if e & 1:
            dist = np.convolve(dist, base)[:nmax + 1]
        base = np.convolve(base, base)[:nmax + 1]
        e >>= 1
    return dist


def otoc_walk(p, n, m):
    """C^+(n,m) = P(S_m >= n) - P(S_m = n-1)/(q^2-1)"""
    d = walk_distribution(p, m, n)
    return 1.0 - d[:n].sum() - d[n - 1] / (q * q - 1)


def vB_D_exact(z):
    """closed forms: mu = sum_j z_j q^{-2(j-1)}, <X^2> = sum_j (2j-1) z_j q^{-2(j-1)}
    v_B = (1-mu)/(1+mu),  D = sigma^2 (1+v_B)^3/2  [C = (1+erf((x-v_B t)/sqrt(2Dt)))/2]"""
    j = np.arange(1, len(z) + 1)
    w = z / q ** (2.0 * (j - 1))
    mu = w.sum(); var = ((2 * j - 1) * w).sum() - mu ** 2
    vB = (1 - mu) / (1 + mu)
    return vB, var * (1 + vB) ** 3 / 2, mu, var


def vB_D_thesis(z):
    """1-step: (2.27)-(2.28); 2-step: (A.58),(A.61) with the exact h_max"""
    z1, z2 = z[0], z[1]
    v1 = (1 - z1) / (1 + z1); D1 = v1 * (1 - v1 ** 2)
    xi = z2 / (q * q * z1)
    h = 0.5 * (1 - 1 / np.sqrt(1 + 4 * xi / (1 - xi) ** 2))
    v2 = (v1 - (1 + v1) * h / 2) / (1 - (1 + v1) * h / 2)
    D2 = D1 * (1 - (1 - v2) * h / 2) / (1 - (1 + v1) * h / 2) ** 2
    return (v1, D1), (v2, D2)
