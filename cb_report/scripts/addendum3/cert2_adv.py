# symmetrised rank-one certificate: zeta_s(V) = [Tr(sigma V)^2 + 2 Tr(sigma V sigma V^T)]/(3D) for symmetric V, 0 else
# sigma = centre-of-mass state: sigma = D^{-1} sum_W det(K_W) W   (real symmetric)
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); r=int(sys.argv[2]); ntr=int(sys.argv[3]); nit=int(sys.argv[4]); D=2**n
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]; eps=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>(n-1-j))&1)@np.linalg.matrix_power(Z,(b>>(n-1-j))&1); W=np.kron(W,w)
            out.append(W); eps.append(1.0 if np.allclose(W,W.T) else -1.0)
    return np.stack(out),np.array(eps)
Wn,eps=paulis(n); Ws=jnp.array(Wn); sym=jnp.array((eps>0).astype(float))
def parts(M):
    F,_=jnp.linalg.qr(M)
    Kc=jnp.einsum('ia,wij,jb->wab',F,Ws,F)
    T=jnp.einsum('vab,wab->vw',Kc,Kc)/D
    s=jnp.linalg.det(Kc)
    sigma=jnp.einsum('w,wij->ij',s,Ws)/D          # sum_W s_W W / D  (s_W=Tr(sigma W) needs W^T; antisym terms vanish)
    sigma=(sigma+sigma.T)/2
    bs=jnp.einsum('ij,wjk,kl,wil->w',sigma,Ws,sigma,Ws)   # Tr(sigma W sigma W^T)
    tw=jnp.einsum('ij,wji->w',sigma,Ws)                    # Tr(sigma W)
    zeta=sym*(tw**2+2*bs)/(3*D)
    return T*T, zeta, s
def obj(M):
    K,z,s=parts(M)
    return D*jnp.linalg.eigvalsh(K-jnp.outer(z,z))[-1]-(r-1)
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
print('n',n,'r',r,'WORST D*lam_max(K-|zeta_s><zeta_s|)-(r-1) =',worst)
