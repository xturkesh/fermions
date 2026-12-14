# Part 4: commutator formula (real Y), dyadic counts = min over information sets, six-vertex marginal formula.
import numpy as np, itertools
rng=np.random.default_rng(9)
eps=list(itertools.product((0,1),repeat=3))
def cube_tensor(D):
    C=np.zeros((D,)*8)
    for s in range(D):
        for a in range(D):
            for b in range(D):
                for c in range(D):
                    C[tuple(s^(e[0]*a)^(e[1]*b)^(e[2]*c) for e in eps)]+=1
    return C/D**2
def Phi(C,Xs,D):
    v=C.astype(complex)
    for t in range(8): v=np.moveaxis(np.tensordot(Xs[t],v,axes=([1],[t])),0,t)
    return D**4*np.vdot(C,v)
def count(D,ranks):
    cnt=0
    for s in range(D):
        for a in range(D):
            for b in range(D):
                for c in range(D):
                    cnt+=all((s^(e[0]*a)^(e[1]*b)^(e[2]*c))<ranks[i] for i,e in enumerate(eps))
    return cnt
ok=True
# information sets = 4-subsets of vertices that are not affine planes
verts=[e[0]*4+e[1]*2+e[2] for e in eps]
infosets=[I for I in itertools.combinations(range(8),4) if (I[0]^I[1]^I[2]^I[3])!=0]
print('number of information sets',len(infosets))
for n in (2,3):
    D=2**n
    for t in range(200):
        ks=rng.integers(0,n+1,size=8); ranks=[2**k for k in ks]
        N=count(D,ranks); m=min(np.prod([ranks[i] for i in I]) for I in infosets)
        ok&=(N==m)
print('dyadic ranks: classical count = min over information sets of prod ranks :',ok)
# (1) commutator formula and (3) six-vertex marginal
for n in (1,2):
    D=2**n; C=cube_tensor(D)
    A=rng.normal(size=(D,D)); Y=A@A.T; Y/=np.linalg.norm(Y)
    F=Phi(C,[Y]*8,D).real
    Fm=np.zeros((D**4,D**4))
    for x in itertools.product(range(D),repeat=4):
        s=x[0]^x[1]^x[2]^x[3]; y=tuple(xi^s for xi in x)
        Fm[((y[0]*D+y[1])*D+y[2])*D+y[3], ((x[0]*D+x[1])*D+x[2])*D+x[3]]=1
    Y4=np.kron(np.kron(Y,Y),np.kron(Y,Y))
    F2=np.trace(Y4@Fm@Y4@Fm); comm=Fm@Y4-Y4@Fm
    print('n',n,'F(vec Y)=',F,' Tr[Y4 F4 Y4 F4]=',F2,' 1-F=',1-F,' 0.5||[F4,Y4]||^2=',0.5*np.sum(comm**2))
    ok&=abs(F-F2)<1e-9 and abs(1-F-0.5*np.sum(comm**2))<1e-9
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.])
def rpaulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.]])
        for i in idx: M=np.kron(M,[I2,X,X@Z,Z][i])
        out.append(M)
    return np.array(out)
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
n=2; D=4; C=cube_tensor(D); Pr=rpaulis(n)
for t in range(3):
    P=[]
    for i in range(6):
        r=rng.integers(1,D+1); U=haar(D); P.append(U[:,:r]@U[:,:r].conj().T)
    # edges along direction 1: vertex index v (e1=0) paired with v+4 ; use edges (0,4),(1,5),(2,6); (3,7) identity
    Xs=[P[0],P[2],P[4],np.eye(D),P[1],P[3],P[5],np.eye(D)]
    lhs=Phi(C,Xs,D).real
    beta=[np.einsum('wij,jk,wlk,il->w',Pr,P[2*i],Pr,P[2*i+1]).real for i in range(3)]   # Tr(W P W^T P'^T)
    rhs=np.sum(beta[0]*beta[1]*beta[2])/D
    print('six-vertex marginal:',lhs,rhs); ok&=abs(lhs-rhs)<1e-8
print('PART4 ALL OK' if ok else 'PART4 FAILURE')
