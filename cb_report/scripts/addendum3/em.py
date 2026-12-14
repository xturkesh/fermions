# EM test: is the characteristic distribution p_psi(P)=<psi|P|psi>^2/D_tot of psi=(UA x UB) psi_cl
# majorized by that of psi_cl ?  (would imply CB for every Renyi index)
import sys, itertools, numpy as np
nA=int(sys.argv[1]); nB=int(sys.argv[2]); ntr=int(sys.argv[3]); mode=sys.argv[4] if len(sys.argv)>4 else 'rand'
rng=np.random.default_rng(int(sys.argv[5]) if len(sys.argv)>5 else 0)
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.]); Yp=1j*X@Z
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,Yp,Z][i])
        out.append(M)
    return np.array(out)
PA=paulis(nA); PB=paulis(nB); DA=2**nA; DB=2**nB; r=min(DA,DB)
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
def pdist(M):   # M: DA x DB matrix of psi
    # <psi|V x W|psi> = Tr(M^+ V M W^T)
    T=np.einsum('ij,vik,kl,wjl->vw',M.conj(),PA,M,PB)
    p=(T.real**2)/(DA*DB)
    return np.sort(p.ravel())[::-1]
worst=-1; nviol=0; worst2=-1
for t in range(ntr):
    if mode=='flat3': mu=np.zeros(r); mu[:3]=1
    elif mode=='geo': q=rng.uniform(0.3,0.95); mu=q**np.arange(r)
    else: mu=np.sort(rng.random(r))[::-1]
    mu=mu/np.linalg.norm(mu)
    Mcl=np.zeros((DA,DB)); Mcl[np.arange(r),np.arange(r)]=mu
    pc=np.cumsum(pdist(Mcl))
    M=haar(DA)@Mcl@haar(DB).T
    pp=pdist(M); pq=np.cumsum(pp)
    d=np.max(pq-pc); worst=max(worst,d)
    if d>1e-9: nviol+=1
    worst2=max(worst2,np.sum(pp**2)-np.sum(pdist(Mcl)**2))
print(nA,nB,mode,'trials',ntr,'majorization violations:',nviol,' worst partial-sum excess:',worst,' worst purity excess:',worst2)
