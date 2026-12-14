import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=3; r=3; D=8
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
def parts(M):
    F,_=jnp.linalg.qr(M)
    Kc=jnp.einsum('ia,wij,jb->wab',F,Ws,F)
    T=jnp.einsum('vab,wab->vw',Kc,Kc)/D
    s=jnp.linalg.det(Kc)
    return T*T, s
def obj(M):
    K,s=parts(M)
    return D*jnp.linalg.eigvalsh(K-jnp.outer(s**2,s**2)/D**2)[-1]-(r-1)
vg=jax.jit(jax.value_and_grad(obj))
rng=np.random.default_rng(0); bestM=None; bestv=-9
for tr in range(6):
    M=jnp.array(rng.normal(size=(D,r))); mo=jnp.zeros_like(M); v=jnp.zeros_like(M); lr=0.03
    for it in range(800):
        val,gr=vg(M)
        if float(val)>bestv: bestv=float(val); bestM=M
        mo=0.9*mo+0.1*gr; v=0.999*v+0.001*gr**2
        M=M+lr*(mo/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
        if it==550: lr=0.004
K,s=parts(bestM); ev=np.sort(np.linalg.eigvalsh(np.array(K)))[::-1]*D
print('violation',bestv)
print('top eigenvalues of D*K:',np.round(ev[:12],5))
print('Tr(DK-2)_+ =',np.clip(ev-2,0,None).sum(),' purity Tr sigma^2 =',float((s**2).sum()/D),' sum s^4/D=',float((s**4).sum()/D))
sv=np.sort(np.array(s**2))[::-1]; print('top s^2:',np.round(sv[:12],4))
F,_=np.linalg.qr(np.array(bestM)); P=F@F.T
beta=np.array([np.trace(P@W@P@W.T) for W in np.array(Ws)]); print('top beta:',np.round(np.sort(beta)[::-1][:12],4))
