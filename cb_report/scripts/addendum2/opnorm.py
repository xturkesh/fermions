# Test: for an m-dim subspace E of C^D (D=2^n), operator Qhat_E = sum_H O_H^dag O_H restricted to the
# N-particle sector of Fock(E). Is lambda_max <= classical value?  usage: python3 opnorm.py n m N seed nstarts
import sys, itertools, numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize
n=int(sys.argv[1]); m=int(sys.argv[2]); N=int(sys.argv[3]); seed=int(sys.argv[4]); nst=int(sys.argv[5])
D=2**n
# planes: all 2-dim subspaces H and their cosets
Hs=set()
for a in range(1,D):
    for b in range(a+1,D):
        Hs.add(tuple(sorted([0,a,b,a^b])))
Hs=sorted(Hs)
planes=[]  # list per H of cosets (sorted 4-tuples)
for H in Hs:
    seen=set(); cos=[]
    for x in range(D):
        c=tuple(sorted([x^h for h in H]))
        if c not in seen:
            seen.add(c); cos.append(c)
    planes.append(cos)
nH=len(Hs)
allpl=np.array([c for cos in planes for c in cos])      # (nH*D/4,4)
plH=np.repeat(np.arange(nH),D//4)
I4=list(itertools.combinations(range(m),4)); idxI={I:i for i,I in enumerate(I4)}
I4a=np.array(I4)
JN=list(itertools.combinations(range(m),N)); KN=list(itertools.combinations(range(m),N-4)); idxK={K:i for i,K in enumerate(KN)}
def perm_sign(p):
    p=list(p); s=1
    for i in range(len(p)):
        while p[i]!=i:
            j=p[i]; p[i],p[j]=p[j],p[i]; s=-s
    return s
# contraction tensor: rows (K index), cols (J index), which I and sign
rows=[];cols=[];which=[];sg=[]
for jj,J in enumerate(JN):
    for I in itertools.combinations(J,4):
        K=tuple(x for x in J if x not in I)
        order=list(I)+list(K)
        pos=[J.index(x) for x in order]
        rows.append(idxK[K]); cols.append(jj); which.append(idxI[I]); sg.append(perm_sign(pos))
rows=np.array(rows);cols=np.array(cols);which=np.array(which);sg=np.array(sg,dtype=float)
nJ=len(JN); nK=len(KN)
def build(params):
    Mx=params[:D*m].reshape(D,m)+1j*params[D*m:].reshape(D,m)
    Bq,_=jnp.linalg.qr(Mx)
    # minors det B[pi, I] for all planes pi and 4-subsets I
    sub=Bq[allpl][:,:,I4a]            # (npl,4,nI,4)
    sub=jnp.transpose(sub,(0,2,1,3))  # (npl,nI,4,4)
    dets=jnp.linalg.det(sub)          # (npl,nI)
    Om=jnp.zeros((nH,len(I4)),dtype=dets.dtype).at[plH].add(dets)   # Omega_H(f_I)
    # operator O_H: (nK x nJ)
    vals=Om[:,which]*sg               # (nH, nnz)
    O=jnp.zeros((nH,nK,nJ),dtype=dets.dtype).at[:,rows,cols].add(vals)
    Q=jnp.einsum('hkj,hkl->jl',jnp.conj(O),O)
    return Q
def lam(params):
    Q=build(params)
    w=jnp.linalg.eigvalsh(Q)
    return w[-1]
def smooth(params):
    Q=build(params)
    w=jnp.linalg.eigvalsh(Q)
    return -jnp.sum(w**8)**(1/8.)
rng=np.random.default_rng(seed)
best=-1
for s in range(nst):
    if s%2==0:
        x0=rng.normal(size=2*D*m)
    else:
        # near-classical start: coordinate subspace on a random m-subset containing structure
        A=np.zeros((D,m)); 
        base=list(range(m)) if s%4==1 else sorted(rng.choice(D,m,replace=False))
        for i,x in enumerate(base): A[x,i]=1
        x0=np.concatenate([A.ravel(),np.zeros(D*m)])+0.15*rng.normal(size=2*D*m)
    r=minimize(smooth,jnp.array(x0),method='BFGS',options={'maxiter':400})
    v=float(lam(r.x)); tr=float(jnp.trace(build(r.x)).real)
    best=max(best,v)
    print('start',s,'lam_max',round(v,6),'trace',round(tr,4),flush=True)
print('BEST',best)
