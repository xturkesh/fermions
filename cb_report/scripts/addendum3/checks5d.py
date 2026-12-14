# Sanity check of the new theorem: CB for local product frames (also adaptive), two-sided, n=2,3.
import numpy as np, itertools, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 3)
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.]); Yp=1j*X@Z
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,Yp,Z][i])
        out.append(M)
    return np.array(out)
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
def Fvec(M,Ps):
    D=M.shape[0]
    L=np.einsum('pij,jk->pik',Ps,M)
    T=np.einsum('pik,qjk,ij->pq',L,Ps,M.conj())
    return np.sum(T.real**4)/D**2
def Fn(d,Ps):
    e=np.einsum('i,pij,j->p',d.conj(),Ps,d).real
    return np.sum(e**4)/len(d)
def prod_unitary(n):
    U=np.array([[1.+0j]])
    for q in range(n): U=np.kron(U,haar(2))
    return U
def adaptive_basis(n):
    # columns: one-way adaptive product basis: basis of qubit k depends on labels of qubits k+1..n
    if n==1: return haar(2)
    Wl=adaptive_basis(n-1); Dl=Wl.shape[0]
    U=np.zeros((2*Dl,2*Dl),dtype=complex)
    for j in range(Dl):
        u=haar(2)
        for i in range(2):
            U[:,i*Dl+j]=np.kron(u[:,i],Wl[:,j])
    return U
for n in (2,3):
    D=2**n; Ps=paulis(n)
    worst_p=-1; worst_a=-1; worst_perm=-1
    for t in range(40 if n==2 else 12):
        kind=t%3
        if kind==0: mu=rng.random(D)
        elif kind==1: k=rng.integers(1,D+1); mu=np.array([1.0]*k+[0.0]*(D-k))
        else: mu=rng.random(D)**4
        mu=np.sort(mu)[::-1]; mu/=np.linalg.norm(mu)
        gg=Fn(mu.astype(complex),Ps)
        UA=prod_unitary(n); UB=prod_unitary(n)
        worst_p=max(worst_p,Fvec(UA@np.diag(mu)@UB.T,Ps)-gg)
        pa=rng.permutation(D); pb=rng.permutation(D)
        worst_perm=max(worst_perm,Fvec(UA[:,pa]@np.diag(mu)@UB[:,pb].T,Ps)-gg)
        UA=adaptive_basis(n)[:,rng.permutation(D)]; UB=adaptive_basis(n)[:,rng.permutation(D)]
        worst_a=max(worst_a,Fvec(UA@np.diag(mu)@UB.T,Ps)-gg)
    print('n',n,'worst F-g: product frames',worst_p,'| product frames with permuted columns',worst_perm,'| adaptive product bases',worst_a)
