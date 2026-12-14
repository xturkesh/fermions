# (Maj2): T(W)=Tr(P1 W P2 W^dag), W in Paulis.  Conjecture: T is majorized by T*(a,b)=c_{r1,r2}(a)=#{x<r1: x^a<r2}.
# usage: python3 maj2.py n r1 r2 seed nstarts
import sys, itertools, numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize
n=int(sys.argv[1]); r1=int(sys.argv[2]); r2=int(sys.argv[3]); seed=int(sys.argv[4]); nst=int(sys.argv[5])
D=2**n
def pauli(a,b):
    M=np.zeros((D,D),dtype=complex)
    for x in range(D):
        M[x^a,x]=(-1)**bin(b&x).count('1')
    return M
Ws=np.array([pauli(a,b) for a in range(D) for b in range(D)])
cst=np.array([sum(1 for x in range(r1) if (x^a)<r2) for a in range(D)])
Tstar=np.sort(np.repeat(cst,D))[::-1]; tau=np.cumsum(Tstar)
Wj=jnp.array(Ws)
def Tfun(params):
    A=params[:2*D*r1].reshape(2,D,r1); B=params[2*D*r1:].reshape(2,D,r2)
    Q1,_=jnp.linalg.qr(A[0]+1j*A[1]); Q2,_=jnp.linalg.qr(B[0]+1j*B[1])
    M=jnp.einsum('xi,wxy,yj->wij',jnp.conj(Q1),Wj,Q2)
    return jnp.sum(jnp.abs(M)**2,axis=(1,2))
def topk(params,k):
    T=jnp.sort(Tfun(params))[::-1]
    return jnp.sum(T[:k])
rng=np.random.default_rng(seed)
worst=-1e9; wk=None
ks=[k for k in range(1,D*D) if tau[k-1]<r1*r2*D-1e-9]
for k in ks:
    f=jax.jit(lambda p,k=k: -topk(p,k))
    best=-1e9
    for s in range(nst):
        x0=rng.normal(size=2*D*(r1+r2))
        r=minimize(f,jnp.array(x0),method='BFGS',options={'maxiter':400})
        best=max(best,float(-r.fun))
    gap=best-tau[k-1]
    if gap>worst: worst=gap; wk=k
    print('k',k,'max topk',round(best,6),'tau',tau[k-1],'gap',round(gap,6),flush=True)
print('WORST gap',worst,'at k',wk)
