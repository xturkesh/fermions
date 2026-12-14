# adversarial search for violations of (Step): 8*sum_w E(sigma(M_w)) <= E(sigma(M))
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
d=int(sys.argv[1]); ntr=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
def Hm(L): return jnp.array([[(-1)**bin(i&j).count('1') for j in range(L)] for i in range(L)],dtype=float)
def Lof(m):
    L=1
    while L<m: L*=2
    return L
Hd=Hm(Lof(d)); H2=Hm(Lof(2*d))
def E(s,H):
    s=jnp.sort(jnp.abs(s))[::-1]; L=H.shape[0]
    v=jnp.zeros(L).at[:s.shape[0]].set(s)
    return jnp.sum((H@v)**4)/L
def sv(M): return jnp.linalg.svd(M,compute_uv=False)
def ratio(M):
    A00=M[:d,:d]; A01=M[:d,d:]; A10=M[d:,:d]; A11=M[d:,d:]
    cs=[(A00+A11)/2,(A00-A11)/2,(A01+A10)/2,(A01-A10)/2]
    lhs=8*sum(E(sv(c),Hd) for c in cs)
    return lhs/E(sv(M),H2)
g=jax.jit(jax.value_and_grad(lambda M: -ratio(M)))
rng=np.random.default_rng(seed); best=0
for tr in range(ntr):
    M=jnp.array(rng.normal(size=(2*d,2*d)))
    if tr%3==1:
        r=rng.integers(1,2*d+1); Q,_=np.linalg.qr(rng.normal(size=(2*d,2*d))); M=jnp.array(Q[:,:r]@Q[:,:r].T+0.05*rng.normal(size=(2*d,2*d)))
    m=jnp.zeros_like(M); v=jnp.zeros_like(M); lr=0.02
    for it in range(1500):
        val,gr=g(M)
        if not np.isfinite(float(val)): break
        m=0.9*m+0.1*gr; v=0.999*v+0.001*gr*gr
        M=M-lr*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-12)
        M=M/jnp.linalg.norm(M)
    r=float(ratio(M)); best=max(best,r)
    s=np.array(sv(M))
    print(tr,'ratio %.9f'%r,'sv',np.round(s/s[0],4),flush=True)
print('BEST',best)
