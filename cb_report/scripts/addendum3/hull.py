# Is the antisymmetric Kramers profile beta_S|_a of a real r-dim subspace a convex combination
# of profiles of classical (stabiliser-basis coordinate) subspaces of the same rank?
import numpy as np, itertools, sys
from scipy.optimize import linprog
n=int(sys.argv[1]); r=int(sys.argv[2]); ntr=int(sys.argv[3]); D=2**n
def pauli(a,b):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); W=np.eye(1)
    for j in range(n):
        w=np.linalg.matrix_power(X,(a>>(n-1-j))&1)@np.linalg.matrix_power(Z,(b>>(n-1-j))&1); W=np.kron(W,w)
    return W
par=lambda v: bin(v).count('1')&1
P={(a,b):pauli(a,b) for a in range(D) for b in range(D)}
anti=[(a,b) for a in range(D) for b in range(D) if par(a&b)==1]
sym=[(a,b) for a in range(D) for b in range(D) if par(a&b)==0 and (a,b)!=(0,0)]
comm=lambda u,v: par(u[0]&v[1])^par(u[1]&v[0])==0
# enumerate maximal isotropic subgroups consisting of symmetric Paulis
def span(gens):
    S={(0,0)}
    for g in gens:
        S=S|{(s[0]^g[0],s[1]^g[1]) for s in S}
    return frozenset(S)
Ls=set()
def rec(gens,S):
    if len(gens)==n:
        Ls.add(S); return
    for g in sym:
        if g in S: continue
        if all(comm(g,h) for h in gens):
            S2=span(gens+[g])
            if all(par(s[0]&s[1])==0 for s in S2):
                rec(gens+[g],S2)
rec([],frozenset({(0,0)}))
Ls=list(Ls); print('n',n,'real Lagrangians',len(Ls),flush=True)
Wanti=np.stack([P[v] for v in anti])
def profile(V):  # V: D x r orthonormal columns
    C=np.einsum('ia,wij,jb->wab',V,Wanti,V)
    return (C**2).sum(axis=(1,2))
cols=[]; 
for L in Ls:
    # joint eigenbasis: project
    M=sum(np.random.rand()*P[v] for v in L)
    w,U=np.linalg.eigh(M)
    for I in itertools.combinations(range(D),r):
        cols.append(profile(U[:,list(I)]))
A=np.array(cols).T
A=np.unique(np.round(A,9),axis=1)
print('classical profiles (distinct):',A.shape[1],flush=True)
rng=np.random.default_rng(0); bad=0
for tr in range(ntr):
    V,_=np.linalg.qr(rng.normal(size=(D,r)))
    b=profile(V)
    res=linprog(np.zeros(A.shape[1]),A_eq=np.vstack([A,np.ones(A.shape[1])]),b_eq=np.concatenate([b,[1.0]]),bounds=(0,None),method='highs')
    ok=(res.status==0)
    if not ok: bad+=1
    print(tr,'feasible' if ok else 'INFEASIBLE',flush=True)
print('infeasible',bad,'of',ntr)
