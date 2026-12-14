import numpy as np, itertools
rng=np.random.default_rng(1)
def paulis(n,cplx=False):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]; eps=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>j)&1)@np.linalg.matrix_power(Z,(b>>j)&1); W=np.kron(W,w)
            out.append(W); eps.append((-1)**bin(a&b).count('1'))
    return np.stack(out),np.array(eps)
# (T3) determinant bound, odd r
for n,r in ((3,3),(3,5),(4,5),(4,7)):
    D=2**n; Ws,eps=paulis(n); mx=0; mxt=0
    for tr in range(200):
        Q,_=np.linalg.qr(rng.normal(size=(D,D)))
        if tr%4==0: Q=np.eye(D)[:,rng.permutation(D)]
        if tr%4==1:
            Q0,_=np.linalg.qr(np.eye(D)+0.2*rng.normal(size=(D,D))); Q=Q0
        V=Q[:,:r]; C=np.einsum('ia,wij,jb->wab',V,Ws,V)
        dets=np.linalg.det(C)**2; beta=(C**2).sum(axis=(1,2))
        mx=max(mx,dets.sum()/D); mxt=max(mxt,np.maximum(beta-(r-1),0).sum()/D)
        assert np.all(np.maximum(beta-(r-1),0)<=dets+1e-9)
    print('T3 n',n,'r',r,'max sum det^2 /D =',mx,' max sum (beta-(r-1))_+ /D =',mxt)
# (T4) first threshold, general spectra
for n in (2,3):
    D=2**n; Ws,eps=paulis(n); worst=-1
    for tr in range(3000):
        lam=np.sort(rng.random(D)**rng.integers(1,4))[::-1]
        if tr%3==0: lam=np.sort(rng.integers(0,3,size=D).astype(float))[::-1]
        Q,_=np.linalg.qr(rng.normal(size=(D,D)))
        if tr%5==0: Q,_=np.linalg.qr(np.eye(D)+0.1*rng.normal(size=(D,D)))
        rho=Q@np.diag(lam)@Q.T
        beta=np.einsum('ij,wjk,kl,wil->w',rho,Ws,rho,Ws)
        p0=(lam**2).sum(); p1=2*(lam[0::2]*lam[1::2]).sum()
        lhs=np.maximum(beta-p1,0).sum(); rhs=D*(p0-p1)
        if rhs>1e-12: worst=max(worst,lhs/rhs)
    print('T4 n',n,'max LHS/RHS',worst)
# (T2) doubling: complex P -> real P_R, e_R(P_R)=8 e_C(P)
def cpaulis(n):
    I=np.eye(2); X=np.array([[0,1],[1,0.]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1])
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        W=np.eye(1)
        for k in idx: W=np.kron(W,[I,X,Y,Z][k])
        out.append(W)
    return np.stack(out)
n=2; D=4; Pc=cpaulis(n); Wr,_=paulis(n+1)
for tr in range(3):
    A=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)); Q,_=np.linalg.qr(A); r=2+tr%2
    P=Q[:,:r]@Q[:,:r].conj().T
    eC=(np.einsum('wij,ji->w',Pc,P).real**4).sum()/D
    PR=np.kron(np.eye(2),P.real)+np.kron(np.array([[0,-1],[1,0.]]),P.imag)
    eR=(np.einsum('wij,ji->w',Wr,PR)**4).sum()/(2*D)
    print('T2 doubling: e_C',eC,' e_R/8',eR/8)
# (T5) convolution of sorted sequences is sorted
bad=0
for tr in range(20000):
    n=rng.integers(1,5); D=2**n; l=np.sort(rng.random(D))[::-1]; m=np.sort(rng.random(D)**2)[::-1]
    c=np.array([sum(l[x]*m[x^a] for x in range(D)) for a in range(D)])
    if np.any(np.diff(c)>1e-12): bad+=1
print('T5 sorted convolution violations',bad)
