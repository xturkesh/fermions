# max over r-dim subspaces of  D^{-1} sum_W det(V^T W V)^2   (claim: <= 2^{v_2(r)})
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); r=int(sys.argv[2]); ntr=int(sys.argv[3]); D=2**n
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
    Q,_=jnp.linalg.qr(M)
    C=jnp.einsum('ia,wij,jb->wab',Q,Ws,Q)
    return jnp.sum(jnp.linalg.det(C)**2)/D
vg=jax.jit(jax.value_and_grad(obj))
rng=np.random.default_rng(0); worst=0
for tr in range(ntr):
    M=rng.normal(size=(D,r)) if tr%2==0 else np.eye(D)[:,:r]+0.4*rng.normal(size=(D,r))
    M=jnp.array(M); m=jnp.zeros_like(M); v=jnp.zeros_like(M); lr=0.03; best=0
    for it in range(1200):
        val,gr=vg(M); best=max(best,float(val))
        m=0.9*m+0.1*gr; v=0.999*v+0.001*gr**2
        M=M+lr*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
        if it==800: lr=0.004
    worst=max(worst,best)
print('n',n,'r',r,'max D^-1 sum det^2 =',worst,' conjectured 2^v =',r & -r)
