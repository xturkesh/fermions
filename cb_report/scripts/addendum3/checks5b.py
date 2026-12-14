# Part 2: monotonicity-under-measurement statements (n_A=n_B=n=2, 4 qubits total; and 1+1)
import numpy as np, itertools
rng=np.random.default_rng(11)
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
    L=np.einsum('pij,jk->pik',Ps,M)           # P M
    R=np.einsum('ij,qkj->qik',M.conj(),Ps)    # conj(M) P'^T-> use Tr(M^+ P M P'^T)=sum conj(M)_{ij} (P M P'^T)_{ij}
    # (P M P'^T)_{ij} = sum_k (PM)_{ik} P'_{jk}
    T=np.einsum('pik,qjk,ij->pq',L,Ps,M.conj())
    return np.sum(T.real**4)/D**2
def Fn(d,Ps):
    D=len(d); e=np.einsum('i,pij,j->p',d.conj(),Ps,d).real
    return np.sum(e**4)/D
def g(mu,Ps):
    return Fn(np.sort(np.abs(mu))[::-1].astype(complex),Ps)
ok=True
for n in (1,2):
    D=2**n; Ps=paulis(n)
    w_mono=-1; w_prod=-1; w_gen=-1; w_two=-1; cnt_two=0
    for t in range(150 if n==2 else 400):
        mu=rng.random(D); mu/=np.linalg.norm(mu); mu=np.sort(mu)[::-1]
        gg=g(mu,Ps)
        # (a) XOR-diagonal bound for general M
        UA=haar(D); UB=haar(D); M=UA@np.diag(mu)@UB.T
        Fv=Fvec(M,Ps)
        bound=0.0; bound2=0.0
        for a in range(D):
            d=np.array([M[x^a,x] for x in range(D)]); p=np.linalg.norm(d)**2
            if p>1e-14:
                bound+=p*Fn(d/np.sqrt(p),Ps); bound2+=p*g(d/np.sqrt(p),Ps)
        w_mono=max(w_mono,Fv-bound); assert bound<=bound2+1e-10
        if bound2>gg+1e-9: cnt_two+=1
        w_two=max(w_two,Fv-gg)
        # (b) one-sided product of single-qubit unitaries
        UA=np.array([[1.+0j]])
        for q in range(n): UA=np.kron(UA,haar(2))
        w_prod=max(w_prod,Fvec(UA@np.diag(mu),Ps)-gg)
        # (c) U_A = sum_a c_a X^a Theta_a built as (diag unitary)(product unitary)(diag unitary)(permutation X^a)
        th1=np.exp(2j*np.pi*rng.random(D)); th2=np.exp(2j*np.pi*rng.random(D))
        U2=np.diag(th1)@UA@np.diag(th2)
        # check flatness of XOR-diagonals of U2
        flat=max(np.ptp([abs(U2[x^a,x]) for x in range(D)]) for a in range(D))
        assert flat<1e-10
        w_gen=max(w_gen,Fvec(U2@np.diag(mu),Ps)-gg)
    print('n',n,': strong monotonicity (XOR-diag) worst F-bound',w_mono,'| product one-sided worst F-g',w_prod,'| flat XOR-diag unitary worst F-g',w_gen,'| general worst F-g',w_two,'| #cases where the XOR-diag bound exceeds g:',cnt_two)
    ok&=(w_mono<1e-9 and w_prod<1e-9 and w_gen<1e-9 and w_two<1e-9)
print('PART2 ALL OK' if ok else 'PART2 FAILURE')
