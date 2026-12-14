# adversarial: maximise D*lam_max(K(P) - Z) - (r-1), Z_{VW}= s_V^2 s_W^2 / D^2, over rank-r real projectors (r odd)
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); r=int(sys.argv[2]); ntr=int(sys.argv[3]); nit=int(sys.argv[4]); D=2**n
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>(n-1-j))&1)@np.linalg.matrix_power(Z,(b>>(n-1-j))&1); W=np.kron(W,w)
            out.append(W)
    return np.stack(out)
Ws=jnp.array(paulis(n))
def obj(M):
    F,_=jnp.linalg.qr(M)
    Kc=jnp.einsum('ia,wij,jb->wab',F,Ws,F)
    T=jnp.einsum('vab,wab->vw',Kc,Kc)/D
    s=jnp.linalg.det(Kc)
    A=T*T-jnp.outer(s**2,s**2)/D**2
    return D*jnp.linalg.eigvalsh(A)[-1]-(r-1)
vg=jax.jit(jax.value_and_grad(obj))
rng=np.random.default_rng(0); worst=-9
for tr in range(ntr):
    M=rng.normal(size=(D,r)) if tr%2==0 else np.eye(D)[:,:r]+0.5*rng.normal(size=(D,r))
    M=jnp.array(M); mo=jnp.zeros_like(M); v=jnp.zeros_like(M); lr=0.03; best=-9
    for it in range(nit):
        val,gr=vg(M); best=max(best,float(val))
        mo=0.9*mo+0.1*gr; v=0.999*v+0.001*gr**2
        M=M+lr*(mo/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
        if it==int(0.7*nit): lr=0.004
    worst=max(worst,best)
    print('trial',tr,'best',best,flush=True)
print('n',n,'r',r,'WORST D*lam_max(K-Z)-(r-1) =',worst)
