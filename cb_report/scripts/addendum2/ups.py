# Upsilon(P) = sum_H ( sum_{pi || H} sqrt(det P[pi,pi]) )^2   vs  Pi(r)   (tight classically when <=1 plane per H, i.e. r<=7)
import sys, itertools, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize as jmin
n=int(sys.argv[1]); r=int(sys.argv[2]); seed=int(sys.argv[3]); nst=int(sys.argv[4]); D=2**n
# enumerate 2-dim subspaces H and their cosets
Hs=set()
for a in range(1,D):
    for h in range(1,D):
        if h!=a: Hs.add(frozenset([0,a,h,a^h]))
Hs=[sorted(H) for H in Hs]
planes=[]; hid=[]
for k,H in enumerate(Hs):
    seen=set()
    for x in range(D):
        pi=tuple(sorted(x^h for h in H))
        if pi not in seen:
            seen.add(pi); planes.append(pi); hid.append(k)
planes=jnp.array(planes); hid=np.array(hid); nH=len(Hs)
Hmat=jnp.array((hid[None,:]==np.arange(nH)[:,None]).astype(float))   # nH x nplanes
def ups(params):
    M=params[:D*r].reshape(D,r)+1j*params[D*r:].reshape(D,r)
    Bq,_=jnp.linalg.qr(M); P=Bq@jnp.conj(Bq.T)
    sub=P[planes[:,:,None],planes[:,None,:]]
    rho=jnp.clip(jnp.real(jnp.linalg.det(sub)),0.0,None)
    s=Hmat@jnp.sqrt(rho+1e-18)
    return jnp.sum(s**2), jnp.sum(rho)
obj=jax.jit(lambda p:-ups(p)[0]); rng=np.random.default_rng(seed)
PI=sum(1 for x in itertools.combinations(range(r),4) if x[0]^x[1]^x[2]^x[3]==0)
B0=np.zeros((D,r)); B0[np.arange(r),np.arange(r)]=1; p0=np.concatenate([B0.ravel(),np.zeros(D*r)])
print('n',n,'r',r,'Pi',PI,'classical Ups',[float(v) for v in ups(jnp.array(p0))],flush=True)
best=-1
for s in range(nst):
    p=rng.normal(size=2*D*r) if s%2==0 else p0+0.3*rng.normal(size=2*D*r)
    res=jmin(obj,jnp.array(p),method='BFGS',options={'maxiter':3000}); v=-float(res.fun); best=max(best,v)
    print(' start',s,round(v,6),flush=True)
print('BEST',best,'Pi',PI)
