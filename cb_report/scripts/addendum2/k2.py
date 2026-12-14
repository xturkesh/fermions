# (K2): for a rank-r projector P on C^4 (x) C^N:  q_H(P) := sum_{y,y'} det_{4x4}(P_{y'y}) <= floor(r/4) ?
import sys, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize as jmin
N=int(sys.argv[1]); r=int(sys.argv[2]); seed=int(sys.argv[3]); nst=int(sys.argv[4]); D=4*N
def qH(params):
    M=params[:D*r].reshape(D,r)+1j*params[D*r:].reshape(D,r)
    Bq,_=jnp.linalg.qr(M)
    P=Bq@jnp.conj(Bq.T)                      # index = y*4+sigma
    P4=P.reshape(N,4,N,4).transpose(0,2,1,3) # [y',y,s,s']
    return jnp.real(jnp.sum(jnp.linalg.det(P4)))
obj=jax.jit(lambda p:-qH(p)); rng=np.random.default_rng(seed)
B0=np.zeros((D,r)); B0[np.arange(r),np.arange(r)]=1
p0=np.concatenate([B0.ravel(),np.zeros(D*r)])
print('N',N,'r',r,'classical',float(qH(jnp.array(p0))),'floor(r/4)',r//4,flush=True)
best=-1
for s in range(nst):
    p=rng.normal(size=2*D*r) if s%2==0 else p0+0.3*rng.normal(size=2*D*r)
    res=jmin(obj,jnp.array(p),method='BFGS',options={'maxiter':4000}); v=-float(res.fun); best=max(best,v)
    print(' start',s,round(v,6),flush=True)
print('BEST',best)
