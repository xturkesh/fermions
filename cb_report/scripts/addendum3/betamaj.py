# test majorization of beta_P(W)=||P W P||_F^2 (W real Paulis) by classical overlaps c_r(a)=|[0,r) cap ([0,r)+a)| (each D times)
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); D=2**n; rs=[int(x) for x in sys.argv[2].split(',')]; nrs=int(sys.argv[3])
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
def beta(X,r):
    Q,_=jnp.linalg.qr(X); V=Q[:,:r]
    M=jnp.einsum('ia,wij,jb->wab',V,Ws,V)
    return jnp.sum(M*M,axis=(1,2))
def topk(X,r,k): return jnp.sum(jnp.sort(beta(X,r))[::-1][:k])
g=jax.jit(jax.value_and_grad(lambda X,r,k: -topk(X,r,k)),static_argnums=(1,2))
rng=np.random.default_rng(0)
for r in rs:
    c=np.array([sum(1 for x in range(r) if (x^a)<r) for a in range(D)],dtype=float)
    cl=np.sort(np.repeat(c,D))[::-1]; cs=np.cumsum(cl)
    worst=-1e9
    ks=sorted(set([D//2,D,D+1,D+D//2,2*D,2*D+1,3*D,4*D,4*D+1,5*D,6*D,8*D,D*D//2]))
    for k in ks:
        if k>=D*D: continue
        best=-1e9
        for rs_ in range(nrs):
            X=jnp.array(rng.normal(size=(D,D)))
            if rs_==0: X=jnp.eye(D)+0.05*X
            m=jnp.zeros_like(X); v=jnp.zeros_like(X)
            for it in range(300):
                val,gr=g(X,r,k)
                m=0.9*m+0.1*gr; v=0.999*v+0.001*gr*gr
                X=X-0.03*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-12)
            best=max(best,-float(val))
        d=best-cs[k-1]; worst=max(worst,d)
        print('n',n,'r',r,'k',k,'best %.5f classical %.5f diff %.2e'%(best,cs[k-1],d),flush=True)
    print('r',r,'WORST',worst,flush=True)
