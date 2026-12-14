# MSV: |Tr(Q M1 x M2 x M3 x M4)| <= E_n(s1*,..,s4*),  M_k = U_k diag(s_k) V_k^+, independent unitaries.
# Tr(Q M1..M4) = D^{-2} sum_P prod_k Tr(M_k P);  E_n(f1..f4) = D^{-1} sum_{x1+x2+x3+x4=0} prod f_k(x_k)
import sys, itertools, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); ncase=int(sys.argv[2]); ntr=int(sys.argv[3]); nit=int(sys.argv[4]); mode=sys.argv[5]; seed=int(sys.argv[6]) if len(sys.argv)>6 else 0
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
H=np.array([[(-1)**bin(a&b).count('1') for b in range(D)] for a in range(D)],dtype=float)
def Ecl(S):  # S: 4 x D sorted
    return float(np.sum(np.prod(S@H,axis=0))/D)
def val(params,S):
    A,B=params
    QA,_=jnp.linalg.qr(A); QB,_=jnp.linalg.qr(B)      # (4,D,D) each
    M=jnp.einsum('kij,kj,klj->kil',QA,S,jnp.conj(QB))
    T=jnp.einsum('kij,pji->kp',M,Ps)
    return jnp.abs(jnp.sum(jnp.prod(T,axis=0)))/D**2
vg=jax.jit(jax.value_and_grad(val)); v=jax.jit(val)
rng=np.random.default_rng(seed)
worst=-9
for c in range(ncase):
    if mode=='flat':
        r=rng.integers(1,D+1,size=4); S=np.array([[1.0 if i<rk else 0.0 for i in range(D)] for rk in r])
    elif mode=='same':
        s=np.sort(rng.random(D))[::-1]; S=np.array([s,s,s,s])
    elif mode=='sameflat':
        rk=rng.integers(1,D+1); S=np.array([[1.0 if i<rk else 0.0 for i in range(D)]]*4)
    else:
        S=np.sort(rng.random((4,D)),axis=1)[:,::-1].copy()
    cl=Ecl(S); Sj=jnp.array(S); best=-9
    for tr in range(ntr):
        A=rng.normal(size=(4,D,D))+1j*rng.normal(size=(4,D,D)); B=rng.normal(size=(4,D,D))+1j*rng.normal(size=(4,D,D))
        if tr==0:
            A=np.eye(D)[None]+0.3*A; B=np.eye(D)[None]+0.3*B
        if mode in('same','sameflat') and tr%2==1:
            A[:]=A[0]; B[:]=B[0]
        p=(jnp.array(A),jnp.array(B)); m=[jnp.zeros_like(p[0]),jnp.zeros_like(p[1])]; vv=0.0
        for it in range(nit):
            f,g=vg(p,Sj); g=[jnp.conj(g[0]),jnp.conj(g[1])]
            m=[0.9*m[i]+0.1*g[i] for i in range(2)]
            vv=0.999*vv+0.001*float(sum(jnp.sum(jnp.abs(gi)**2) for gi in g))
            p=tuple(p[i]+0.05*m[i]/(np.sqrt(vv)+1e-14)*np.sqrt(p[i].size) for i in range(2))
        best=max(best,float(v(p,Sj)))
    rat=best/cl
    if rat>worst:
        worst=rat; print('case',c,'ratio',rat,'classical',cl,'best',best,'S' if mode!='flat' else 'ranks',(S.round(3).tolist() if mode not in('flat','sameflat') else S.sum(1).tolist()),flush=True)
print('WORST ratio',worst)
