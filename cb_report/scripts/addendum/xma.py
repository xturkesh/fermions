# Antisymmetric cross-correlation majorization test (XMa): for a flag A<=B of projectors (ranks k<=kp),
# tau_V = ||A^dag V conj(B)||_2^2 = Tr(P_A V conj(P_B) V) for ANTISYMMETRIC Paulis V only,
# compared with the classical profile c(a) = #{i<k : i^a < kp}, a != 0, each value D/2 times.
# usage: python3 xma.py n k kp seed nstarts kinds...
import sys, itertools, numpy as np, jax, jax.numpy as jnp
from jax import config; config.update("jax_enable_x64", True)
from scipy.optimize import minimize
n=int(sys.argv[1]); k=int(sys.argv[2]); kp=int(sys.argv[3]); seed=int(sys.argv[4]); nst=int(sys.argv[5]); kinds=sys.argv[6:]
D=2**n
I2=np.eye(2); Xm=np.array([[0,1],[1,0]]); Ym=np.array([[0,-1j],[1j,0]]); Zm=np.diag([1.,-1.])
PA=[]
for idx in itertools.product(range(4),repeat=n):
    if sum(1 for q in idx if q==2)%2==0: continue
    M=np.array([[1.0+0j]])
    for q in idx: M=np.kron(M,[I2,Xm,Ym,Zm][q])
    PA.append(M)
assert len(PA)==D*(D-1)//2
PA=jnp.array(np.array(PA))
ccl=np.array([sum(1 for i in range(k) if (i^a)<kp) for a in range(1,D)],dtype=float)
def phi(c,kind):
    if kind[0]=='p': return c**float(kind[1:])
    th=float(kind[1:]); return 0.05*jax.nn.softplus((c-th)/0.05)
def phin(c,kind):
    if kind[0]=='p': return c**float(kind[1:])
    th=float(kind[1:]); return 0.05*np.logaddexp(0,(c-th)/0.05)
def tau(x):
    Z=(x[:D*kp]+1j*x[D*kp:]).reshape(D,kp); Q,_=jnp.linalg.qr(Z); QA=Q[:,:k]
    M=jnp.einsum('xa,vxy,yb->vab',QA.conj(),PA,Q.conj())
    return jnp.sum(jnp.abs(M)**2,axis=(1,2))
nvar=2*D*kp
rng=np.random.default_rng(seed)
for kind in kinds:
    cl=(D/2)*np.sum(phin(ccl,kind))
    f=jax.jit(lambda x: -jnp.sum(phi(tau(x),kind))); g=jax.jit(jax.grad(lambda x: -jnp.sum(phi(tau(x),kind))))
    best=-1
    for s in range(nst):
        x0=rng.normal(size=nvar)
        res=minimize(lambda x: float(f(x)), x0, jac=lambda x: np.array(g(x)), method='L-BFGS-B', options=dict(maxiter=3000))
        best=max(best,-res.fun)
    print(f'n={n} k={k} kp={kp} flag-anti {kind}: max found {best:.6f}  classical {cl:.6f}  ratio {best/cl:.6f}',flush=True)
