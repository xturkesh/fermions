# 8-linear nested-projector version of CB (layer-cake form), n qubits, common frame U:
# Phi_U(r1..r8) = D^{-2} sum_{P,P'} prod_{k=1..4} Tr(P A_k P' B_k),  A_k = U Pi_{r_k} U^+, B_k = U Pi_{r_{4+k}} U^+
# claim: Phi_U <= Phi_1 (classical value).  Adversarial test over complex U.
import sys, itertools, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); ntr=int(sys.argv[2]); nit=int(sys.argv[3]); seed=int(sys.argv[4]) if len(sys.argv)>4 else 0
maxt=int(sys.argv[5]) if len(sys.argv)>5 else 10**9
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
    Qm,R=jnp.linalg.qr(M)
    U=Qm
    A=jnp.einsum('ij,kj,lj->kil',U,masks,jnp.conj(U))   # 8 projectors (8,D,D)
    PA=jnp.einsum('pij,kjl->pkil',Ps,A[:4])             # P A_k
    PB=jnp.einsum('pij,kjl->pkil',Ps,A[4:])             # P' B_k
    T=jnp.einsum('pkij,qkji->pqk',PA,PB)                # Tr(P A_k P' B_k)
    return jnp.real(jnp.sum(jnp.prod(T,axis=2)))/D**2
vg=jax.jit(jax.value_and_grad(lambda M,masks: phi(M,masks)))
ph=jax.jit(phi)
def mask(r): return np.array([1.0 if i<r else 0.0 for i in range(D)])
rng=np.random.default_rng(seed)
# canonical representatives: sort the 4 pairs (r_k, r_{4+k})
tuples=set()
for r in itertools.product(range(1,D+1),repeat=8):
    pairs=sorted((min(r[k],r[4+k]),max(r[k],r[4+k])) for k in range(4))
    # swapping A_k<->B_k for a single k is not a symmetry in general; keep ordered pairs but sort the list
    pairs=sorted((r[k],r[4+k]) for k in range(4))
    alt=sorted((r[4+k],r[k]) for k in range(4))
    tuples.add(min(tuple(pairs),tuple(alt)))
tuples=sorted(tuples)
print('n',n,'tuples',len(tuples),flush=True)
worst=-9; wt=None; cnt=0
order=rng.permutation(len(tuples))
for ti in order[:maxt]:
    t=tuples[ti]
    r=[p[0] for p in t]+[p[1] for p in t]
    if all(x==D for x in r): continue
    masks=jnp.array(np.array([mask(x) for x in r]))
    cl=float(ph(jnp.eye(D,dtype=jnp.complex128),masks))
    best=-9
    for tr in range(ntr):
        M=jnp.array(rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)))
        if tr==0: M=jnp.eye(D,dtype=jnp.complex128)+0.3*M
        lr=0.2; m=jnp.zeros_like(M); v=0.0
        for it in range(nit):
            val,g=vg(M,masks); g=jnp.conj(g)
            m=0.9*m+0.1*g; v=0.999*v+0.001*float(jnp.sum(jnp.abs(g)**2))
            M=M+lr*m/(np.sqrt(v)+1e-12)*np.sqrt(M.size)*0.05
        val=float(ph(M,masks)); best=max(best,val)
    d=best-cl; cnt+=1
    if d>worst: worst=d; wt=(r,cl,best); print('new worst diff',d,'tuple',r,'classical',cl,'best',best,flush=True)
print('done',cnt,'tuples; worst diff',worst,wt)
