# Test (MAJ-K): eigenvalues of K(Y) = T_Y o T_Y (Hadamard square of the Pauli transfer matrix of A -> Y A Y)
# weakly majorised by the classical values c(a,b)/D, c(a,b)=sum_x y_x y_{x+a} y_{x+b} y_{x+a+b}, y sorted.
import numpy as np, sys
n=int(sys.argv[1]); ntr=int(sys.argv[2]); mode=sys.argv[3] if len(sys.argv)>3 else 'real'
D=2**n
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
def Kspec(Y):
    # T_{VW} = D^{-1} Tr(V^T Y W Y^T)
    A=np.einsum('vij,jk->vik',Ws.transpose(0,2,1),Y)      # V^T Y
    B=np.einsum('wij,jk->wik',Ws,Y.T)                      # W Y^T
    T=np.einsum('vik,wki->vw',A,B)/D
    K=np.abs(T)**2
    return np.sort(np.linalg.eigvalsh((K+K.T)/2))[::-1]
def classical(mu):
    y=np.zeros(D); y[:len(mu)]=np.sort(mu)[::-1]
    c=[]
    for a in range(D):
        for b in range(D):
            c.append(sum(y[x]*y[x^a]*y[x^b]*y[x^a^b] for x in range(D))/D)
    return np.sort(np.array(c))[::-1]
rng=np.random.default_rng(1); worst=-1e9; wm=None
for tr in range(ntr):
    kind=tr%4
    if kind==0: r=rng.integers(1,D+1); mu=np.ones(r)
    elif kind==1: mu=rng.random(D)
    elif kind==2: mu=rng.random(D)**4
    else: r=rng.integers(2,D+1); mu=np.concatenate([np.ones(r-1),[rng.random()]])
    mu=mu/np.linalg.norm(mu)
    y=np.zeros(D); y[:len(mu)]=mu
    if mode=='real':
        O,_=np.linalg.qr(rng.normal(size=(D,D)))
    else:
        O,_=np.linalg.qr(rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)))
    if tr%3==0:  # near-classical perturbation
        G=rng.normal(size=(D,D)); G=G-G.T
        import scipy.linalg as sl
        O=sl.expm(0.3*rng.random()*G)
    Y=O@np.diag(y)@O.conj().T
    ev=Kspec(Y); cl=classical(mu)
    d=np.cumsum(ev)-np.cumsum(cl)
    if d.max()>worst: worst=d.max(); wm=(tr,int(d.argmax())+1,float(d.max()),kind)
print('n',n,mode,'trials',ntr,'worst (cum eig - cum classical) =',worst,wm)
