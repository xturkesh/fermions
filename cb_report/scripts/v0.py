"""Phase-free value V0 for d=4 (K=2) via Halmos data.
   Lambda = sum_j sum_{e,e'} conj(gam_e(j)) gam_e'(j) M_{ee'}(j);  V0 uses |gam|."""
import numpy as np, sys, itertools
from scipy.optimize import minimize
from lam import Ncl
C = np.array([[ (x ^ (h if w&1 else 0) ^ (k if w&2 else 0) ^ (l if w&4 else 0)) for w in range(8)]
              for x in range(2) for h in range(2) for k in range(2) for l in range(2)])   # 16 codewords
G1 = np.zeros((2,)*8); 
for c in C: G1[tuple(c)] = 1.0
def U2(p):
    a, b, c_, d_ = p
    return np.array([[np.exp(1j*b)*np.cos(a), -np.exp(1j*c_)*np.sin(a)],
                     [np.exp(1j*d_)*np.sin(a),  np.exp(1j*(c_+d_-b))*np.cos(a)]])
def gammas(Us):
    # Us[w][b] 2x2 unitary; returns gam[e, j0..j7]
    out = np.zeros((16,) + (2,)*8, dtype=complex)
    for ei, e in enumerate(C):
        T = G1.astype(complex)
        for w in range(8):
            U = Us[w][e[w]]
            # contract index w (c_w) with conj(U[c_w, j_w])
            T = np.moveaxis(np.tensordot(T, U.conj(), axes=([w], [0])), -1, w)
        out[ei] = T
    return out
def values(r, x, phasefree=True):
    # x: per site: 2 unitaries (8 params) + 2 angles
    x = x.reshape(8, 10)
    Us = [[U2(x[w, 0:4]), U2(x[w, 4:8])] for w in range(8)]
    gam = gammas(Us)                       # (16, 2^8)
    # pi_{w,j}: 2x2 real matrices
    pis = []
    for w in range(8):
        th = x[w, 8:10]
        def gen(t): 
            n = np.array([np.cos(t), np.sin(t)]); return np.outer(n, n)
        if r[w] == 1: p = [gen(th[0]), np.zeros((2, 2))]
        elif r[w] == 2: p = [gen(th[0]), gen(th[1])]
        elif r[w] == 3: p = [np.eye(2), gen(th[0])]
        else: p = [np.eye(2), np.eye(2)]
        pis.append(p)
    # M_{ee'}(j) = prod_w pis[w][j_w][e_w, e'_w]
    tot = 0.0; tot0 = 0.0
    g = gam.reshape(16, 256); ga = np.abs(g)
    Mfull = np.ones((16, 16, 256))
    js = np.array(list(itertools.product(range(2), repeat=8)))   # (256, 8)
    for w in range(8):
        P = np.array(pis[w])              # (2, 2, 2): j, b, b'
        Mw = P[js[:, w]][:, C[:, w]][:, :, C[:, w]]             # (256, 16, 16)
        Mfull *= np.transpose(Mw, (1, 2, 0))
    lam = np.einsum('ej,fj,efj->', g.conj(), g, Mfull).real
    v0 = np.einsum("ej,fj,efj->", ga, ga, np.abs(Mfull))
    return lam, v0
if __name__ == "__main__":
    seed = int(sys.argv[1]); rng = np.random.default_rng(seed)
    ntr = int(sys.argv[2])
    for trial in range(ntr):
        r = rng.integers(1, 5, size=8)
        N = Ncl(r, 4)
        best = (-1, None)
        for rep in range(4):
            x0 = rng.uniform(0, 2*np.pi, size=80)
            f = lambda x: -values(r, x)[1]
            res = minimize(f, x0, method='L-BFGS-B', options={'maxiter': 300})
            if -res.fun > best[0]: best = (-res.fun, res.x)
        lam, v0 = values(r, best[1])
        print(tuple(int(t) for t in r), "N=", N, "sup V0 ~", round(v0, 6), "Lambda there", round(lam, 6), flush=True)
