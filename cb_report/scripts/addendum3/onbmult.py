# exact multiplicities via Lanczos started from a basis vector (right G-transitivity => diag of spectral projectors constant)
import sys, numpy as np, scipy.sparse as sp
N=int(sys.argv[1])
M=sp.load_npz('onb_M_%d.npz'%N); n=M.shape[0]
v=np.zeros(n); v[0]=1
V=[v]; al=[]; be=[]
for it in range(60):
    w=M@V[-1]; a=V[-1]@w; al.append(a); w-=a*V[-1]
    if len(V)>1: w-=be[-1]*V[-2]
    for u in V: w-=(u@w)*u
    for u in V: w-=(u@w)*u
    b=np.linalg.norm(w)
    if b<1e-7: break
    be.append(b); V.append(w/b)
k=len(al)
T=np.diag(al)+np.diag(be[:k-1],1)+np.diag(be[:k-1],-1)
ev,evec=np.linalg.eigh(T)
print('N',N,'n',n,'distinct',k)
for e,wt in zip(ev,evec[0]**2): print('  %.6f  mult %.3f'%(e,wt*n))
