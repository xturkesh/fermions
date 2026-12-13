"""Direct evaluator of Lambda(M_0..M_7) = <Gamma| (x)_w M_w |Gamma> for general d x d matrices (d=2^m),
   Gamma = sum over affine phi: F_2^3 -> F_2^m of |phi(000),...,phi(111)>.  No conjugation conventions."""
import numpy as np, itertools
_L = {}
def codewords(d):
    if d not in _L:
        L = []
        for x in range(d):
            for h in range(d):
                for k in range(d):
                    for l in range(d):
                        L.append([x ^ (h if w & 1 else 0) ^ (k if w & 2 else 0) ^ (l if w & 4 else 0) for w in range(8)])
        _L[d] = np.array(L)
    return _L[d]
def Lam(Ms):
    d = Ms[0].shape[0]; L = codewords(d)
    G = None
    for w in range(8):
        g = Ms[w][L[:, w][:, None], L[:, w][None, :]]
        G = g.astype(complex) if G is None else G * g
    return G.sum()
def Lam_grads(Ms):
    d = Ms[0].shape[0]; L = codewords(d)
    gs = [Ms[w][L[:, w][:, None], L[:, w][None, :]].astype(complex) for w in range(8)]
    # prefix/suffix products
    pre = [None] * 9; suf = [None] * 9
    pre[0] = np.ones_like(gs[0]); suf[8] = np.ones_like(gs[0])
    for w in range(8): pre[w + 1] = pre[w] * gs[w]
    for w in range(7, -1, -1): suf[w] = suf[w + 1] * gs[w]
    val = pre[8].sum(); grads = []
    for w in range(8):
        cof = pre[w] * suf[w + 1]
        idx = (L[:, w][:, None] * d + L[:, w][None, :]).ravel()
        gr = np.bincount(idx, weights=cof.real.ravel(), minlength=d * d) + 1j * np.bincount(idx, weights=cof.imag.ravel(), minlength=d * d)
        grads.append(gr.reshape(d, d))   # dLam/dM_w[x,y]
    return val, grads
def Ncl(r, d):
    return Lam([np.diag((np.arange(d) < r[w]).astype(float)) for w in range(8)]).real
if __name__ == "__main__":
    from multi import Lcount
    rng = np.random.default_rng(0)
    r = rng.integers(1, 5, size=8)
    print(Ncl(r, 4), Lcount(4, r))
    # check projector invariance under transversal Clifford H on first qubit
    Hd = np.kron(np.array([[1, 1], [1, -1]]) / np.sqrt(2), np.eye(2))
    Ms = [Hd @ np.diag((np.arange(4) < r[w]).astype(float)) @ Hd for w in range(8)]
    print(Lam(Ms))
