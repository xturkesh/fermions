# (Maj2) threshold form: for integer t, sum_W (T(W)-t)_+ <= D*sum_a (c(a)-t)_+ ,  T(W)=Tr(P1 W P2 W^dag)
# usage: python3 maj2t.py n r1 r2 seed nstarts [same]   (same=1 -> P2 = conj(P1))
import sys, numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize
n=int(sys.argv[1]); r1=int(sys.argv[2]); r2=int(sys.argv[3]); seed=int(sys.argv[4]); nst=int(sys.argv[5])
same=int(sys.argv[6]) if len(sys.argv)>6 else 0
D=2**n
xs=np.arange(D)
def pauli(a,b):
    M=np.zeros((D,D))
    for x in range(D): M[x^a,x]=(-1)**bin(b&x).count('1')
    return M
Wj=jnp.array(np.array([pauli(a,b) for a in range(D) for b in range(D)]))
cst=np.array([sum(1 for x in range(r1) if (x^a)<r2) for a in range(D)])
def Tfun(params):
    A=params[:2*D*r1].reshape(2,D,r1)
    Q1,_=jnp.linalg.qr(A[0]+1j*A[1])
    if same: Q2=jnp.conj(Q1)
    else:
        B=params[2*D*r1:].reshape(2,D,r2); Q2,_=jnp.linalg.qr(B[0]+1j*B[1])
    M=jnp.einsum('xi,wxy,yj->wij',jnp.conj(Q1),Wj,Q2)
    return jnp.sum(jnp.abs(M)**2,axis=(1,2))
rng=np.random.default_rng(seed)
npar=2*D*r1 if same else 2*D*(r1+r2)
worst=-1e9
for t in range(0,min(r1,r2)):
    rhs=D*np.sum(np.maximum(cst-t,0))
    f=jax.jit(lambda p,t=t: -jnp.sum(jnp.maximum(Tfun(p)-t,0.0)))
    best=-1e9
    for s in range(nst):
        x0=rng.normal(size=npar)
        if s%2==1:   # start near classical
            A=np.zeros((2,D,r1)); A[0,:r1,:]=np.eye(r1); x0a=A.ravel()
            if same: x0=x0a+0.3*rng.normal(size=npar)
            else:
                B=np.zeros((2,D,r2)); B[0,:r2,:]=np.eye(r2); x0=np.concatenate([x0a,B.ravel()])+0.3*rng.normal(size=npar)
        r=minimize(f,jnp.array(x0),method='BFGS',options={'maxiter':600})
        best=max(best,float(-r.fun))
    print('t',t,'max LHS',round(best,6),'RHS',rhs,'gap',round(best-rhs,6),flush=True)
    worst=max(worst,best-rhs)
print('WORST gap',worst)
