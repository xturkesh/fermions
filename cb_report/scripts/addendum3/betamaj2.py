# general spectra: beta_rho(W)=Tr(rho W rho W^T)  majorized by classical profile (lam*lam)(a), each D times ?
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); D=2**n; ntr=int(sys.argv[2]); nrs=int(sys.argv[3]); seed=int(sys.argv[4]) if len(sys.argv)>4 else 0
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>j)&1)@np.linalg.matrix_power(Z,(b>>j)&1); W=np.kron(W,w)
            out.append(W)
    return np.stack(out)
Ws=jnp.array(paulis(n))
def beta(X,lam):
    Q,_=jnp.linalg.qr(X); rho=Q@jnp.diag(lam)@Q.T
    return jnp.einsum('ij,wjk,kl,wil->w',rho,Ws,rho,Ws)
def topk(X,lam,k): return jnp.sum(jnp.sort(beta(X,lam))[::-1][:k])
g=jax.jit(jax.value_and_grad(lambda X,lam,k: -topk(X,lam,k)),static_argnums=2)
rng=np.random.default_rng(seed); worst=-1e9
for tr in range(ntr):
    t=rng.integers(0,3)
    if t==0: lam=np.sort(rng.random(D))[::-1]
    elif t==1: lam=np.sort(rng.random(D)**4)[::-1]
    else: lam=np.sort(rng.integers(0,3,size=D).astype(float))[::-1]
    conv=np.array([sum(lam[x]*lam[x^a] for x in range(D)) for a in range(D)])
    cl=np.sort(np.repeat(conv,D))[::-1]; cs=np.cumsum(cl)
    assert np.all(np.diff(conv)<=1e-12)
    ks=sorted(set(list(rng.integers(1,D*D,size=6))+[D,D+1,2*D,3*D]))
    for k in ks:
        k=int(k); best=-1e9
        for rs_ in range(nrs):
            X=jnp.array(rng.normal(size=(D,D)))
            if rs_==0: X=jnp.eye(D)+0.05*X
            m=jnp.zeros_like(X); v=jnp.zeros_like(X)
            for it in range(300):
                val,gr=g(X,jnp.array(lam),k)
                m=0.9*m+0.1*gr; v=0.999*v+0.001*gr*gr
                X=X-0.03*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-12)
            best=max(best,-float(val))
        d=(best-cs[k-1])/cs[-1]; worst=max(worst,d)
        if d>1e-8: print('VIOL n',n,'k',k,'lam',np.round(lam,4),'best',best,'cl',cs[k-1],flush=True)
    print(tr,'typ',t,'worst rel so far %.3e'%worst,flush=True)
