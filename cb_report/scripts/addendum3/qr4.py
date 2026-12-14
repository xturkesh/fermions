# (QR4): |Tr F4 (A x B x C x D)| <= T(sigma(A),sigma(B),sigma(C),sigma(D)), independent real matrices
import numpy as np, sys, itertools
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); D=2**n; ntr=int(sys.argv[2]); mode=sys.argv[3] if len(sys.argv)>3 else 'gen'
# real Paulis
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); I=np.eye(2)
    out=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                aj=(a>>j)&1; bj=(b>>j)&1
                w=np.linalg.matrix_power(X,aj)@np.linalg.matrix_power(Z,bj)
                W=np.kron(W,w)
            eps=(-1)**bin(a&b).count('1')
            out.append((W,eps))
    return out
P=paulis(n); Ws=jnp.array(np.stack([w for w,e in P])); eps=jnp.array(np.array([e for w,e in P],dtype=float))
def form(Ms):
    t=jnp.ones(len(P))
    for M in Ms: t=t*jnp.einsum('wij,ji->w',Ws,M)
    return jnp.sum(eps*t)/D
def Tcl(sig):
    # sum over i^j^k^l=0
    H=np.array([[(-1)**bin(i&j).count('1') for j in range(D)] for i in range(D)],dtype=float)
    p=np.ones(D)
    for s in sig: p=p*(H@s)
    return p.sum()/D
def orth(X):
    A=X-X.T
    return jax.scipy.linalg.expm(A)
def mats(params,sig):
    Ms=[]
    for k in range(4):
        U=orth(params[2*k]); V=orth(params[2*k+1])
        Ms.append(U@jnp.diag(sig[k])@V.T)
    return Ms
def matsym(params,sig):
    U=orth(params[0]); M=U@jnp.diag(sig[0])@U.T
    return [M,M,M,M]
rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 0)
worst=-1e9
for tr in range(ntr):
    typ=rng.integers(0,3)
    if typ==0: sig=[np.sort(rng.random(D))[::-1] for _ in range(4)]
    elif typ==1:
        sig=[]
        for k in range(4):
            r=rng.integers(1,D+1); s=np.zeros(D); s[:r]=1; sig.append(s)
    else:
        sig=[np.sort(rng.random(D)**3)[::-1] for _ in range(4)]
    if mode=='sym': sig=[sig[0]]*4
    sigj=[jnp.array(s) for s in sig]
    f=(lambda p: -form(matsym(p,sigj))) if mode=='sym' else (lambda p: -form(mats(p,sigj)))
    g=jax.jit(jax.value_and_grad(f))
    best=-1e9
    for rs in range(6):
        params=[jnp.array(rng.normal(size=(D,D))*(0.3 if rs%2 else 1.5)) for _ in range(8)]
        # adam
        m=[jnp.zeros((D,D))]*8; v=[jnp.zeros((D,D))]*8; lr=0.05
        for it in range(600):
            val,gr=g(params)
            m=[0.9*a+0.1*b for a,b in zip(m,gr)]; v=[0.999*a+0.001*b*b for a,b in zip(v,gr)]
            mh=[a/(1-0.9**(it+1)) for a in m]; vh=[a/(1-0.999**(it+1)) for a in v]
            params=[p-lr*a/(jnp.sqrt(b)+1e-9) for p,a,b in zip(params,mh,vh)]
        best=max(best,-float(val))
    bound=Tcl(sig)
    worst=max(worst,best-bound)
    print(tr,'typ',typ,'max form %.6f  bound %.6f  diff %.2e'%(best,bound,best-bound),flush=True)
print('WORST diff',worst)
