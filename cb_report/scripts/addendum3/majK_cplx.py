# adversarial MAJ-K test with complex unitaries: K = t o t (complex Hadamard square), t_{VW}=Tr(V^T Y W Y^T)/D, Y=U mu U^dagger
import numpy as np, sys
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); spec=sys.argv[2]; ntr=int(sys.argv[3]); nit=int(sys.argv[4]); variant=sys.argv[5]  # 'K' or 'Kp'
ms=[int(x) for x in sys.argv[6].split(',')] if len(sys.argv)>6 else None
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
Ws=jnp.array(paulis(n)).astype(jnp.complex128); WsT=jnp.transpose(Ws,(0,2,1))
rng=np.random.default_rng(0)
if spec.startswith('flat'): r=int(spec[4:]); mu=np.ones(r)
elif spec=='rand': mu=np.sort(rng.random(D))[::-1]
elif spec=='geo': mu=0.7**np.arange(D)
mu=mu/np.linalg.norm(mu); y=np.zeros(D); y[:len(mu)]=mu
cl=np.sort(np.array([sum(y[x]*y[x^a]*y[x^b]*y[x^a^b] for x in range(D))/D for a in range(D) for b in range(D)]))[::-1]; ccum=np.cumsum(cl)
yj=jnp.array(y).astype(jnp.complex128)
def spec_of(Mr,Mi):
    U,_=jnp.linalg.qr(Mr+1j*Mi)
    Y=(U*yj[None,:])@U.conj().T
    A=jnp.einsum('vij,jk->vik',WsT,Y); B=jnp.einsum('wij,jk->wik',Ws,Y.T)
    t=jnp.einsum('vik,wki->vw',A,B)/D
    K=t*t if variant=='K' else (t*t.conj())
    K=(K+K.conj().T)/2
    return jnp.linalg.eigvalsh(K)
def make(m):
    def obj(Mr,Mi): return jnp.sum(spec_of(Mr,Mi)[-m:])
    return jax.jit(jax.value_and_grad(obj,argnums=(0,1)))
if ms is None: ms=list(range(1,D*D+1))
print('n',n,'spec',spec,'variant',variant); worst=-1
for m in ms:
    vg=make(m); best=0
    for tr in range(ntr):
        Mr=jnp.array(rng.normal(size=(D,D)) if tr%2==0 else np.eye(D)+0.3*rng.normal(size=(D,D))); Mi=jnp.array((1.0 if tr%2==0 else 0.3)*rng.normal(size=(D,D)))
        mo=[jnp.zeros((D,D))]*2; v=[jnp.zeros((D,D))]*2; lr=0.03; P=[Mr,Mi]
        for it in range(nit):
            val,gr=vg(P[0],P[1]); best=max(best,float(val))
            for k in range(2):
                mo[k]=0.9*mo[k]+0.1*gr[k]; v[k]=0.999*v[k]+0.001*gr[k]**2
                P[k]=P[k]+lr*(mo[k]/(1-0.9**(it+1)))/(jnp.sqrt(v[k]/(1-0.999**(it+1)))+1e-9)
            if it==int(0.7*nit): lr=0.004
    ratio=best/ccum[m-1]; worst=max(worst,ratio)
    print('m',m,'ratio',round(ratio,8),flush=True)
print('WORST ratio',worst)
