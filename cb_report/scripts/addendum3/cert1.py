# test: for odd r, rank-r real projector P with frame V:  K(P) - D^{-2}[s_V^2 s_W^2]  <=  (r-1)/D ?
# K_{VW} = (Tr(V^T P W P)/D)^2 ,  s_W = det(frame^T W frame)
import numpy as np, sys
n=int(sys.argv[1]); r=int(sys.argv[2]); ntr=int(sys.argv[3]); D=2**n
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>(n-1-j))&1)@np.linalg.matrix_power(Z,(b>>(n-1-j))&1); W=np.kron(W,w)
            out.append(W)
    return np.stack(out)
Ws=paulis(n)
rng=np.random.default_rng(0); worst=-9; w2=-9; w3=-9
for tr in range(ntr):
    if tr%3==0: M=rng.normal(size=(D,r))
    else: M=np.eye(D)[:,:r]+ (0.02 if tr%3==1 else 0.5)*rng.normal(size=(D,r))
    F,_=np.linalg.qr(M); P=F@F.T
    Kc=np.einsum('ia,wij,jb->wab',F,Ws,F)             # r x r compressed Paulis
    T=np.einsum('vab,wab->vw',Kc,Kc)/D
    K=T*T
    s=np.linalg.det(Kc)
    ev=np.linalg.eigvalsh(K)
    Z=np.outer(s**2,s**2)/D**2
    lam=np.linalg.eigvalsh(K-Z)[-1]
    worst=max(worst,lam*D-(r-1))
    w2=max(w2,(np.clip(ev*D-(r-1),0,None)).sum()-1)        # threshold statement Tr(DK-(r-1))_+ <= 1
    w3=max(w3,(np.clip(ev*D-(r-1),0,None)).sum()-(s**2).sum()/D)  # refined: <= Tr sigma^2
print('n',n,'r',r,'max[D lam_max(K-Z)-(r-1)] =',worst,'| max[Tr(DK-(r-1))_+ -1] =',w2,'| vs purity:',w3)
