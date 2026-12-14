# adversarial test of majorization  (Tr(W rho)^2)_W  <  (lambda_hat(b)^2)_b
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); D=2**n; ntr=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]
    for a in range(2**n):
        for b in range(2**n):
            if bin(a&b).count('1')%2: continue   # symmetric only (antisymmetric give 0 on symmetric rho)
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>j)&1)@np.linalg.matrix_power(Z,(b>>j)&1); W=np.kron(W,w)
            out.append(W)
    return np.stack(out)
Ws=jnp.array(paulis(n)); H=np.array([[(-1)**bin(i&j).count('1') for j in range(D)] for i in range(D)],dtype=float)
def tvec(X,lam):
    Q=jax.scipy.linalg.expm(X-X.T); rho=Q@jnp.diag(lam)@Q.T
    return jnp.einsum('wij,ji->w',Ws,rho)**2
def topk(X,lam,k):
    t=tvec(X,lam); return jnp.sum(jnp.sort(t)[::-1][:k])
g=jax.jit(jax.value_and_grad(lambda X,lam,k: -topk(X,lam,k)),static_argnums=2)
rng=np.random.default_rng(seed); worst=-1e9
for tr in range(ntr):
    t=rng.integers(0,3)
    if t==0: lam=np.sort(rng.random(D))[::-1]
    elif t==1: lam=np.zeros(D); lam[:rng.integers(2,D)]=1
    else: lam=np.sort(rng.random(D)**3)[::-1]
    tb=np.sort((H@lam)**2)[::-1]; cs=np.cumsum(tb)
    for k in range(2,D):
        best=-1e9
        for rs in range(3):
            X=jnp.array(rng.normal(size=(D,D))*(1.0 if rs else 0.1))
            m=jnp.zeros_like(X); v=jnp.zeros_like(X)
            for it in range(400):
                val,gr=g(X,jnp.array(lam),k)
                m=0.9*m+0.1*gr; v=0.999*v+0.001*gr*gr
                X=X-0.03*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-12)
            best=max(best,-float(val))
        rel=(best-cs[k-1])/cs[-1]
        worst=max(worst,rel)
        if rel>1e-7: print('VIOL n',n,'k',k,'lam',np.round(lam,4),'best',best,'bound',cs[k-1],flush=True)
    print(tr,'typ',t,'worst so far %.3e'%worst,flush=True)
