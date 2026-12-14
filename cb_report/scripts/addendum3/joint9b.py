import numpy as np, scipy.sparse as sp
def lanc(M,steps=200):
    n=M.shape[0]; v=np.zeros(n); v[0]=1; V=[v]; al=[]; be=[]
    for it in range(steps):
        w=M@V[-1]; a=V[-1]@w; al.append(a); w-=a*V[-1]
        if len(V)>1: w-=be[-1]*V[-2]
        for u in V: w-=(u@w)*u
        for u in V: w-=(u@w)*u
        b=np.linalg.norm(w)
        if b<1e-6: break
        be.append(b); V.append(w/b)
    k=len(al); T=np.diag(al)+np.diag(be[:k-1],1)+np.diag(be[:k-1],-1)
    ev,evec=np.linalg.eigh(T); wt=evec[0]**2*n
    return [(e,m) for e,m in zip(ev,wt) if m>0.5]
T4=sp.load_npz('onb_M_9.npz'); T6=sp.load_npz('onb_T6_9.npz'); T8=sp.load_npz('onb_T8_9.npz')
C=T4+T6+T8
# joint spectrum of (X, C): use X + 1000*C  (C integer eigenvalues)
for name,X in (('T4',T4),('A',T4+T8),('T8',T8)):
    res=lanc(X+1000.0*C)
    out=[]
    for e,m in res:
        c=round(e/1000.0); x=e-1000.0*c
        out.append((int(c)-36,round(x,3),round(m,1)))
    print(name,'(C, value, mult):')
    for o in sorted(out): print('   ',o)
