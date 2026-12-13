# Cross-correlation majorization test (XM): tau_W = Tr(A W B W) = ||A W B||_2^2 for projectors A (rank k), B (rank kp)
# compared with classical profile c(a) = #{i<k : i^a < kp}, each value D times.  Maximise sum_W phi(tau_W).
# usage: python3 xm.py n k kp mode seed nstarts kinds...   mode: flag (A<=B from one unitary) | indep
import sys, itertools, numpy as np, jax, jax.numpy as jnp
from jax import config; config.update("jax_enable_x64", True)
from scipy.optimize import minimize
n=int(sys.argv[1]); k=int(sys.argv[2]); kp=int(sys.argv[3]); mode=sys.argv[4]; seed=int(sys.argv[5]); nst=int(sys.argv[6]); kinds=sys.argv[7:]
D=2**n
I2=np.eye(2); Xm=np.array([[0,1],[1,0]]); Ym=np.array([[0,-1j],[1j,0]]); Zm=np.diag([1.,-1.])
PA=[]
for idx in itertools.product(range(4),repeat=n):
    M=np.array([[1.0+0j]])
    for q in idx: M=np.kron(M,[I2,Xm,Ym,Zm][q])
    PA.append(M)
PA=jnp.array(np.array(PA))
ccl=np.array([sum(1 for i in range(k) if (i^a)<kp) for a in range(D)],dtype=float)
def phi(c,kind):
    if kind[0]=='p': return c**float(kind[1:])
    if kind[0]=='s':
        th=float(kind[1:]); return 0.05*jax.nn.softplus((c-th)/0.05)
def phin(c,kind):
    if kind[0]=='p': return c**float(kind[1:])
    th=float(kind[1:]); return 0.05*np.logaddexp(0,(c-th)/0.05)
def frames(x):
    if mode=='flag':
        Z=(x[:D*kp]+1j*x[D*kp:]).reshape(D,kp); Q,_=jnp.linalg.qr(Z); return Q[:,:k],Q
    else:
        Z=(x[:D*k]+1j*x[D*k:2*D*k]).reshape(D,k); QA,_=jnp.linalg.qr(Z)
        y=x[2*D*k:]; Z2=(y[:D*kp]+1j*y[D*kp:]).reshape(D,kp); QB,_=jnp.linalg.qr(Z2); return QA,QB
def tau(x):
    QA,QB=frames(x)
    M=jnp.einsum('xa,vxy,yb->vab',QA.conj(),PA,QB)
    return jnp.sum(jnp.abs(M)**2,axis=(1,2))
nvar=2*D*kp if mode=='flag' else 2*D*k+2*D*kp
rng=np.random.default_rng(seed)
for kind in kinds:
    cl=D*np.sum(phin(ccl,kind))
    f=jax.jit(lambda x: -jnp.sum(phi(tau(x),kind))); g=jax.jit(jax.grad(lambda x: -jnp.sum(phi(tau(x),kind))))
    best=-1
    for s in range(nst):
        x0=rng.normal(size=nvar)
        res=minimize(lambda x: float(f(x)), x0, jac=lambda x: np.array(g(x)), method='L-BFGS-B', options=dict(maxiter=3000))
        best=max(best,-res.fun)
    print(f'n={n} k={k} kp={kp} {mode} {kind}: max found {best:.6f}  classical {cl:.6f}  ratio {best/cl:.6f}',flush=True)
