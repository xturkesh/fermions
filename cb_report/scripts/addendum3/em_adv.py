# Adversarial EM test: maximise the sum of the m largest entries of p_psi(P)=<psi|P|psi>^2/D_tot over local unitaries
import sys, itertools, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
nA=int(sys.argv[1]); nB=int(sys.argv[2]); mode=sys.argv[3]; ntr=int(sys.argv[4]); nit=int(sys.argv[5])
ms=sys.argv[6] if len(sys.argv)>6 else 'all'; seed=int(sys.argv[7]) if len(sys.argv)>7 else 0
rng=np.random.default_rng(seed)
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.]); Yp=1j*X@Z
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,Yp,Z][i])
        out.append(M)
    return np.array(out)
PA=jnp.array(paulis(nA)); PB=jnp.array(paulis(nB)); DA=2**nA; DB=2**nB; r=min(DA,DB); N=(DA*DB)**2
def spec(mode):
    if mode.startswith('flat'): k=int(mode[4:]); mu=np.zeros(r); mu[:k]=1
    elif mode=='geo': q=rng.uniform(0.3,0.95); mu=q**np.arange(r)
    elif mode.startswith('two'): k=int(mode[3:]); mu=np.full(r,0.35); mu[:k]=1
    else: mu=np.sort(rng.random(r))[::-1]
    return mu/np.linalg.norm(mu)
def pd(params,Mcl):
    A,B=params
    UA,_=jnp.linalg.qr(A); UB,_=jnp.linalg.qr(B)
    M=UA@Mcl@UB.T
    T=jnp.einsum('ij,vik,kl,wjl->vw',jnp.conj(M),PA,M,PB)
    return jnp.sort((jnp.real(T)**2).ravel()/(DA*DB))
def make(m):
    f=lambda params,Mcl: jnp.sum(pd(params,Mcl)[-m:])
    return jax.jit(jax.value_and_grad(f)), jax.jit(f)
mlist=range(1,N+1) if ms=='all' else [int(x) for x in ms.split(',')]
worst=-9
ncase=int(sys.argv[8]) if len(sys.argv)>8 else 1
for case in range(ncase):
  mu=spec(mode)
  Mcl=np.zeros((DA,DB)); Mcl[np.arange(r),np.arange(r)]=mu; Mcl=jnp.array(Mcl,dtype=jnp.complex128)
  pc=np.cumsum(np.array(pd((jnp.eye(DA,dtype=jnp.complex128),jnp.eye(DB,dtype=jnp.complex128)),Mcl))[::-1])
  for m in mlist:
    vg,f=make(m); best=-9
    for tr in range(ntr):
        A=rng.normal(size=(DA,DA))+1j*rng.normal(size=(DA,DA)); B=rng.normal(size=(DB,DB))+1j*rng.normal(size=(DB,DB))
        if tr%2==0: A=np.eye(DA)+0.25*A; B=np.eye(DB)+0.25*B
        p=(jnp.array(A),jnp.array(B)); mm=[jnp.zeros_like(p[0]),jnp.zeros_like(p[1])]; vv=0.0
        for it in range(nit):
            val,g=vg(p,Mcl); g=[jnp.conj(g[0]),jnp.conj(g[1])]
            mm=[0.9*mm[i]+0.1*g[i] for i in range(2)]
            vv=0.99*vv+0.01*float(sum(jnp.sum(jnp.abs(gi)**2) for gi in g))
            step=0.03 if it<nit*0.7 else 0.006
            p=tuple(p[i]+step*mm[i]/(np.sqrt(vv)+1e-14)*np.sqrt(p[i].size) for i in range(2))
        best=max(best,float(f(p,Mcl)))
    d=best-pc[m-1]
    if d>worst: worst=d; print('case',case,'m',m,'best',best,'classical',pc[m-1],'excess',d,flush=True)
print('WORST excess',worst)
