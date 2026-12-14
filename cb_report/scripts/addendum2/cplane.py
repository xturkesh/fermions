# Test of (c): f2(P) := (1/4D) sum_V e_4(B^dag V B) <= Pi(r) = max # affine planes in an r-subset (initial segment)
import sys, itertools, numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize as jmin
n=int(sys.argv[1]); r=int(sys.argv[2]); seed=int(sys.argv[3]); nst=int(sys.argv[4])
D=2**n
def paulis(n):
    X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1]).astype(complex); I=np.eye(2,dtype=complex); Y=1j*X@Z
    out=[]
    for lab in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for l in lab: M=np.kron(M,[I,X,Y,Z][l])
        out.append(M)
    return np.array(out)
PV=jnp.array(paulis(n))
def planes_count(r):
    c=0
    for x in itertools.combinations(range(r),4):
        if x[0]^x[1]^x[2]^x[3]==0: c+=1
    return c
PI=planes_count(r)
def f2(params):
    M=params[:D*r].reshape(D,r)+1j*params[D*r:].reshape(D,r)
    Bq,_=jnp.linalg.qr(M)
    K=jnp.einsum('ia,vij,jb->vab',jnp.conj(Bq),PV,Bq)
    K2=K@K; p1=jnp.real(jnp.trace(K,axis1=1,axis2=2)); p2=jnp.real(jnp.trace(K2,axis1=1,axis2=2))
    p3=jnp.real(jnp.trace(K2@K,axis1=1,axis2=2)); p4=jnp.real(jnp.trace(K2@K2,axis1=1,axis2=2))
    e4=(p1**4-6*p1**2*p2+3*p2**2+8*p1*p3-6*p4)/24
    return jnp.sum(e4)/(4*D)
obj=jax.jit(lambda p:-f2(p)); 
rng=np.random.default_rng(seed)
# sanity: classical
B0=np.zeros((D,r)); B0[np.arange(r),np.arange(r)]=1
p0=np.concatenate([B0.ravel(),np.zeros(D*r)])
print('n',n,'r',r,'Pi(r)',PI,'classical f2',float(f2(jnp.array(p0))),flush=True)
best=-1
for s in range(nst):
    if s%3==0: p=rng.normal(size=2*D*r)
    elif s%3==1: p=p0+0.3*rng.normal(size=2*D*r)
    else: p=p0+0.05*rng.normal(size=2*D*r)
    res=jmin(obj,jnp.array(p),method='BFGS',options={'maxiter':3000})
    v=-float(res.fun); best=max(best,v)
    print(' start',s,'max f2',round(v,6),flush=True)
print('BEST',best,'vs Pi',PI,'ratio',best/max(PI,1e-9))
