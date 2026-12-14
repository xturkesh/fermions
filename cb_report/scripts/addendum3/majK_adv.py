# adversarial test of (MAJ-K): maximise the Ky Fan m-norm of K(Y)=T_Y o T_Y over Y = O diag(y) O^T
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); spec=sys.argv[2]; ntr=int(sys.argv[3]); nit=int(sys.argv[4]) if len(sys.argv)>4 else 600
ms=[int(x) for x in sys.argv[5].split(',')] if len(sys.argv)>5 else None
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
Ws=jnp.array(paulis(n)); WsT=jnp.transpose(Ws,(0,2,1))
rng=np.random.default_rng(int(sys.argv[6]) if len(sys.argv)>6 else 0)
if spec.startswith('flat'): r=int(spec[4:]); mu=np.ones(r)
elif spec=='rand': mu=np.sort(rng.random(D))[::-1]
elif spec=='geo': mu=0.7**np.arange(D)
elif spec.startswith('two'): r=int(spec[3:]); mu=np.concatenate([np.ones(r),0.5*np.ones(D-r)])
mu=mu/np.linalg.norm(mu); y=np.zeros(D); y[:len(mu)]=mu
cl=[]
for a in range(D):
    for b in range(D):
        cl.append(sum(y[x]*y[x^a]*y[x^b]*y[x^a^b] for x in range(D))/D)
cl=np.sort(np.array(cl))[::-1]; ccum=np.cumsum(cl)
yj=jnp.array(y)
def spec_of(M):
    O,_=jnp.linalg.qr(M)
    Y=(O*yj[None,:])@O.T
    A=jnp.einsum('vij,jk->vik',WsT,Y); B=jnp.einsum('wij,jk->wik',Ws,Y)
    T=jnp.einsum('vik,wki->vw',A,B)/D
    return jnp.linalg.eigvalsh(T*T)
def make(m):
    def obj(M): return jnp.sum(spec_of(M)[-m:])
    return jax.jit(jax.value_and_grad(obj))
if ms is None: ms=list(range(1,D*D+1))
print('n',n,'spec',spec,'mu',np.round(mu,4))
worst=-1
for m in ms:
    vg=make(m); best=0
    for tr in range(ntr):
        M=rng.normal(size=(D,D)) if tr%2==0 else np.eye(D)+0.3*rng.normal(size=(D,D))
        M=jnp.array(M); mo=jnp.zeros_like(M); v=jnp.zeros_like(M); lr=0.03
        for it in range(nit):
            val,gr=vg(M); best=max(best,float(val))
            mo=0.9*mo+0.1*gr; v=0.999*v+0.001*gr**2
            M=M+lr*(mo/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
            if it==int(0.7*nit): lr=0.004
    ratio=best/ccum[m-1]; worst=max(worst,ratio)
    print('m',m,'max KyFan',round(best,8),'classical',round(ccum[m-1],8),'ratio',round(ratio,8),flush=True)
print('WORST ratio',worst)
