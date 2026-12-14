# (OP+): Slater sea F (dim m) + k correlated particles phi in Lambda^k(F^perp):
#   lambda_max of Qhat restricted to { F ^ phi } <= Pi(m+k) ?    usage: python3 opplus.py n m k seed nstarts
import sys, itertools, numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize
n=int(sys.argv[1]); m=int(sys.argv[2]); k=int(sys.argv[3]); seed=int(sys.argv[4]); nst=int(sys.argv[5])
D=2**n; N=m+k
Hs=sorted({tuple(sorted([0,a,b,a^b])) for a in range(1,D) for b in range(a+1,D)})
planes=[]
for H in Hs:
    planes.append(sorted({tuple(sorted(x^h for h in H)) for x in range(D)}))
nH=len(Hs)
allpl=np.array([c for cos in planes for c in cos]); plH=np.repeat(np.arange(nH),D//4)
# columns: N-subsets J of [0,D) containing [0,m)
JN=[tuple(range(m))+J for J in itertools.combinations(range(m,D),k)]
I4set={}; rows=[];cols=[];which=[];sg=[]; Kidx={}
def perm_sign(p):
    p=list(p); s=1
    for i in range(len(p)):
        while p[i]!=i:
            j=p[i]; p[i],p[j]=p[j],p[i]; s=-s
    return s
for jj,J in enumerate(JN):
    for I in itertools.combinations(J,4):
        K=tuple(x for x in J if x not in I)
        if I not in I4set: I4set[I]=len(I4set)
        if K not in Kidx: Kidx[K]=len(Kidx)
        pos=[J.index(x) for x in list(I)+list(K)]
        rows.append(Kidx[K]); cols.append(jj); which.append(I4set[I]); sg.append(perm_sign(pos))
I4a=np.array(list(I4set.keys())); rows=np.array(rows);cols=np.array(cols);which=np.array(which);sg=np.array(sg,dtype=float)
nJ=len(JN); nK=len(Kidx)
print('dims: nJ',nJ,'nK',nK,'nI',len(I4a),flush=True)
def build(params):
    Mx=params[:D*D].reshape(D,D)+1j*params[D*D:].reshape(D,D)
    Bq,_=jnp.linalg.qr(Mx)
    sub=Bq[allpl][:,:,I4a]; sub=jnp.transpose(sub,(0,2,1,3)); dets=jnp.linalg.det(sub)
    Om=jnp.zeros((nH,len(I4a)),dtype=dets.dtype).at[plH].add(dets)
    vals=Om[:,which]*sg
    O=jnp.zeros((nH,nK,nJ),dtype=dets.dtype).at[:,rows,cols].add(vals)
    return jnp.einsum('hkj,hkl->jl',jnp.conj(O),O)
def lam(params): return jnp.linalg.eigvalsh(build(params))[-1]
def smooth(params):
    w=jnp.linalg.eigvalsh(build(params)); return -jnp.sum(jnp.abs(w)**8)**(1/8.)
rng=np.random.default_rng(seed); best=-1
for s in range(nst):
    if s%2==0: x0=rng.normal(size=2*D*D)
    else:
        A=np.eye(D)[:,rng.permutation(D)] if s%4==3 else np.eye(D)
        x0=np.concatenate([A.ravel(),np.zeros(D*D)])+0.2*rng.normal(size=2*D*D)
    r=minimize(smooth,jnp.array(x0),method='BFGS',options={'maxiter':300})
    v=float(lam(r.x)); best=max(best,v)
    print('start',s,'lam_max',round(v,6),flush=True)
print('BEST',best)
