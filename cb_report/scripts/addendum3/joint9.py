import numpy as np, scipy.sparse as sp
def lanc(M):
    n=M.shape[0]; v=np.zeros(n); v[0]=1; V=[v]; al=[]; be=[]
    for it in range(80):
        w=M@V[-1]; a=V[-1]@w; al.append(a); w-=a*V[-1]
        if len(V)>1: w-=be[-1]*V[-2]
        for u in V: w-=(u@w)*u
        for u in V: w-=(u@w)*u
        b=np.linalg.norm(w)
        if b<1e-7: break
        be.append(b); V.append(w/b)
    k=len(al); T=np.diag(al)+np.diag(be[:k-1],1)+np.diag(be[:k-1],-1)
    ev,evec=np.linalg.eigh(T); wt=evec[0]**2*n
    return [(round(e,4),round(m,1)) for e,m in zip(ev,wt) if m>0.5]
T4=sp.load_npz('onb_M_9.npz'); T6=sp.load_npz('onb_T6_9.npz'); T8=sp.load_npz('onb_T8_9.npz')
print('T8',lanc(T8))
print('T6',lanc(T6))
print('A=T4+T8',lanc(T4+T8))
print('T4+T6',lanc(T4+T6))
print('C=T4+T6+T8-36',lanc(T4+T6+T8))
