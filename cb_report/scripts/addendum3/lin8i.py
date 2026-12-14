# 8-linear cube form with INDEPENDENT frames: Phi = D^{-2} sum_{P,P'} prod_{k=1..4} Tr(P A_k P' B_k),
# A_k = U_k Pi_{r_k} U_k^+,  B_k = U_{4+k} Pi_{r_{4+k}} U_{4+k}^+ ; claim Phi <= classical (all U = 1).
import sys, itertools, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); ncase=int(sys.argv[2]); ntr=int(sys.argv[3]); nit=int(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 0
mode=sys.argv[6] if len(sys.argv)>6 else 'flat'
D=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.]); Yp=1j*X@Z
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,Yp,Z][i])
        out.append(M)
    return np.array(out)
Ps=jnp.array(paulis(n))
def phi(M,masks):
    U,_=jnp.linalg.qr(M)                                  # (8,D,D)
    A=jnp.einsum('kij,kj,klj->kil',U,masks,jnp.conj(U))
    PA=jnp.einsum('pij,kjl->pkil',Ps,A[:4]); PB=jnp.einsum('pij,kjl->pkil',Ps,A[4:])
    T=jnp.einsum('pkij,qkji->pqk',PA,PB)
    return jnp.real(jnp.sum(jnp.prod(T,axis=2)))/D**2
vg=jax.jit(jax.value_and_grad(phi)); ph=jax.jit(phi)
rng=np.random.default_rng(seed)
E8=jnp.array(np.array([np.eye(D)]*8),dtype=jnp.complex128)
worst=-9
for c in range(ncase):
    if mode=='flat':
        r=rng.integers(1,D+1,size=8); S=np.array([[1.0 if i<rk else 0.0 for i in range(D)] for rk in r])
        if np.all(r==D): continue
    else:
        S=np.sort(rng.random((8,D)),axis=1)[:,::-1].copy()
    Sj=jnp.array(S); cl=float(ph(E8,Sj)); best=-9
    for tr in range(ntr):
        M=rng.normal(size=(8,D,D))+1j*rng.normal(size=(8,D,D))
        if tr%2==0: M=np.eye(D)[None]+0.3*M
        M=jnp.array(M); m=jnp.zeros_like(M); v=0.0
        for it in range(nit):
            val,g=vg(M,Sj); g=jnp.conj(g)
            m=0.9*m+0.1*g; v=0.99*v+0.01*float(jnp.sum(jnp.abs(g)**2))
            step=0.04 if it<0.7*nit else 0.008
            M=M+step*m/(np.sqrt(v)+1e-14)*np.sqrt(M.size)
        best=max(best,float(ph(M,Sj)))
    rat=best/cl
    if rat>worst: worst=rat; print('case',c,'ratio',rat,'classical',cl,'best',best,(S.sum(1).astype(int).tolist() if mode=='flat' else ''),flush=True)
print('WORST ratio',worst)
