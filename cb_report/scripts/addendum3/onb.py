# Regular-representation test of (F_N): F^ acts on e_sgn C[O_N(F_2)] = span of oriented unordered ONBs of F_2^N.
# usage: python3 onb.py N [nlanczos]
import sys, itertools, numpy as np, time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
N=int(sys.argv[1]); nl=int(sys.argv[2]) if len(sys.argv)>2 else 120
t0=time.time()
rng=np.random.default_rng(1)
mult=rng.integers(1,2**63-1,size=N,dtype=np.uint64)|np.uint64(1)
def key(A):  # A sorted rows (m,N) uint64 -> hash
    h=np.zeros(A.shape[0],dtype=np.uint64)
    for j in range(N):
        h=(h*np.uint64(0x9E3779B97F4A7C15))^(A[:,j]*mult[j]+np.uint64(j+1))
        h^=(h>>np.uint64(29))
    return h
Ks=list(itertools.combinations(range(N),4))
def step(F):
    # returns list of (newsorted, sign) for each K
    out=[]
    for K in Ks:
        s=F[:,K[0]]^F[:,K[1]]^F[:,K[2]]^F[:,K[3]]
        G=F.copy()
        for k in K: G[:,k]^=s
        # sign of sorting permutation = parity of inversions
        inv=np.zeros(F.shape[0],dtype=np.int64)
        for a in range(N):
            for b in range(a+1,N):
                inv+= (G[:,a]>G[:,b])
        G.sort(axis=1)
        out.append((G,1-2*(inv&1)))
    return out
start=np.array([[1<<i for i in range(N)]],dtype=np.uint64)
start.sort(axis=1)
allA=[start]; allk=key(start)
frontier=start
while frontier.shape[0]>0:
    newlist=[]
    for G,sg in step(frontier):
        newlist.append(G)
    cand=np.concatenate(newlist,axis=0)
    ck=key(cand)
    u,idx=np.unique(ck,return_index=True)
    cand=cand[idx]; ck=u
    mask=~np.isin(ck,allk)
    frontier=cand[mask]
    if frontier.shape[0]>0:
        allA.append(frontier); allk=np.concatenate([allk,ck[mask]])
    print('level size',frontier.shape[0],'total',allk.shape[0],'t',round(time.time()-t0,1),flush=True)
A=np.concatenate(allA,axis=0); n=A.shape[0]
order=np.argsort(allk); sk=allk[order]
print('N',N,'num ONB',n,flush=True)
rows=[];cols=[];vals=[]
B=1<<16
for st in range(0,n,B):
    F=A[st:st+B]
    for G,sg in step(F):
        k=key(G); pos=np.searchsorted(sk,k); assert np.all(sk[pos]==k)
        rows.append(order[pos]); cols.append(np.arange(st,st+F.shape[0])); vals.append(sg.astype(np.int8))
rows=np.concatenate(rows);cols=np.concatenate(cols);vals=np.concatenate(vals)
M=coo_matrix((vals.astype(np.float64),(rows,cols)),shape=(n,n)).tocsr()
print('nnz',M.nnz,'sym err',abs(M-M.T).max(),'t',round(time.time()-t0,1),flush=True)
np.save('onb_A_%d.npy'%N,A)
import scipy.sparse as sp
sp.save_npz('onb_M_%d.npz'%N,M)
# Lanczos with full reorthogonalization to get distinct eigenvalues
v=rng.standard_normal(n); v/=np.linalg.norm(v)
V=[v]; al=[]; be=[]
for it in range(nl):
    w=M@V[-1]
    a=V[-1]@w; al.append(a)
    w-=a*V[-1]
    if len(V)>1: w-=be[-1]*V[-2]
    for u in V: w-=(u@w)*u
    for u in V: w-=(u@w)*u
    b=np.linalg.norm(w)
    if b<1e-8: print('breakdown at',it+1); break
    be.append(b); V.append(w/b)
k=len(al)
T=np.diag(al)+np.diag(be[:k-1],1)+np.diag(be[:k-1],-1)
ev,evec=np.linalg.eigh(T)
wts=evec[0]**2
print('distinct eigenvalues (Ritz, weight*dim):')
for e,wt in zip(ev,wts): print('  %.6f  ~mult %.1f'%(e,wt*n))
print('t',round(time.time()-t0,1))
