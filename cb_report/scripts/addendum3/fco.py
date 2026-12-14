# Test thresholds of beta-majorization and the stronger Fock convex-order (FCO) statement.
# usage: python3 fco.py n r s ntrials mode   (mode: beta | fco)
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); r=int(sys.argv[2]); s=float(sys.argv[3]); ntr=int(sys.argv[4]); mode=sys.argv[5]
NIT=int(sys.argv[7]) if len(sys.argv)>7 else 1500
seed=int(sys.argv[6]) if len(sys.argv)>6 else 0
D=2**n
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
c=np.array([sum(1 for x in range(r) if (x^a)<r) for a in range(D)])
cl_beta=D*np.maximum(c-s,0).sum()
print('classical profile',c,' classical bound',cl_beta,flush=True)
def esym(K,r):
    # elementary symmetric polynomials of eigenvalues of K (batch) via Newton identities
    ps=[]; Kp=K
    for j in range(1,r+1):
        ps.append(jnp.trace(Kp,axis1=-2,axis2=-1)); Kp=Kp@K
    e=[jnp.ones_like(ps[0])]
    for k in range(1,r+1):
        acc=0
        for i in range(1,k+1): acc=acc+(-1)**(i-1)*e[k-i]*ps[i-1]
        e.append(acc/k)
    return e
# coefficients: g(N)=(N-s)_+ on integers 0..r = sum_k a_k C(N,k)
g=np.maximum(np.arange(r+1)-s,0.0)
a=np.zeros(r+1)
for k in range(r+1):
    a[k]=sum((-1)**(k-i)*np.math.comb(k,i)*g[i] for i in range(k+1)) if hasattr(np,'math') else 0
import math
a=np.array([sum((-1)**(k-i)*math.comb(k,i)*g[i] for i in range(k+1)) for k in range(r+1)])
def obj(M):
    Q,_=jnp.linalg.qr(M)
    C=jnp.einsum('ia,wij,jb->wab',Q,Ws,Q)
    K=C@jnp.swapaxes(C,-1,-2)
    if mode=='beta':
        beta=jnp.trace(K,axis1=-2,axis2=-1)
        return jnp.sum(jnp.maximum(beta-s,0.0))
    e=esym(K,r)
    tot=0
    for k in range(r+1): tot=tot+a[k]*e[k]
    return jnp.sum(tot)
vg=jax.jit(jax.value_and_grad(obj))
rng=np.random.default_rng(seed); worst=-1
for tr in range(ntr):
    typ=tr%3
    if typ==0: M=rng.normal(size=(D,r))
    elif typ==1: M=np.eye(D)[:,:r]+0.3*rng.normal(size=(D,r))
    else:
        M=np.eye(D)[:,rng.permutation(D)[:r]]+0.6*rng.normal(size=(D,r))
    M=jnp.array(M); m=jnp.zeros_like(M); v=jnp.zeros_like(M); lr=0.03; best=-1
    for it in range(NIT):
        val,gr=vg(M); best=max(best,float(val))
        m=0.9*m+0.1*gr; v=0.999*v+0.001*gr**2
        M=M+lr*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
        if it==1000: lr=0.005
    worst=max(worst,best/cl_beta)
    print(tr,typ,'best',best,'ratio',best/cl_beta,flush=True)
print('WORST ratio',worst)
