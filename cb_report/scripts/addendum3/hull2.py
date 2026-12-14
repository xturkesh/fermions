# Hull test by constraint generation: is beta_S|_a in conv{classical profiles of rank r}?
# usage: python3 hull2.py n r ntrials [mode]   mode: rand | dbl (S = T (x) R^2 with dim T = r/2 on n-1 qubits)
import numpy as np, itertools, sys
from scipy.optimize import linprog
n=int(sys.argv[1]); r=int(sys.argv[2]); ntr=int(sys.argv[3]); mode=sys.argv[4] if len(sys.argv)>4 else 'rand'
D=2**n
par=lambda v: bin(v).count('1')&1
def pauli(a,b,n=n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); W=np.eye(1)
    for j in range(n):
        w=np.linalg.matrix_power(X,(a>>(n-1-j))&1)@np.linalg.matrix_power(Z,(b>>(n-1-j))&1); W=np.kron(W,w)
    return W
anti=[(a,b) for a in range(D) for b in range(D) if par(a&b)==1]
Wanti=np.stack([pauli(a,b) for a,b in anti])
# real Lagrangians via random real-Clifford walk on generator tableaus
rng=np.random.default_rng(1)
def canon(gens):
    S={(0,0)}
    for g in gens: S=S|{(s[0]^g[0],s[1]^g[1]) for s in S}
    return frozenset(S)
target=1
for i in range(n): target*=(2**i+1)
Ls={}
gens=[(0,1<<i) for i in range(n)]
Ls[canon(gens)]=list(gens)
it=0
while len(Ls)<target and it<200000:
    it+=1
    k=rng.integers(3); i=rng.integers(n); j=rng.integers(n)
    new=[]
    for (a,b) in gens:
        if k==0:  # H_i : swap bits
            ai=(a>>i)&1; bi=(b>>i)&1
            a=(a&~(1<<i))|(bi<<i); b=(b&~(1<<i))|(ai<<i)
        elif k==1 and i!=j:  # CZ_ij
            ai=(a>>i)&1; aj=(a>>j)&1
            b^=(aj<<i); b^=(ai<<j)
        elif k==2 and i!=j:  # CNOT i->j
            ai=(a>>i)&1; bj=(b>>j)&1
            a^=(ai<<j); b^=(bj<<i)
        new.append((a,b))
    gens=new
    key=canon(gens)
    if key not in Ls: Ls[key]=list(gens)
print('n',n,'r',r,'real Lagrangians',len(Ls),'target',target,flush=True)
comm=lambda u,v: par(u[0]&v[1])^par(u[1]&v[0])
# for each L: label of each antisymmetric V : a_L(V) in F_2^n (nonzero)
labels=[]
for key,g in Ls.items():
    labels.append(np.array([sum(comm(v,g[i])<<i for i in range(n)) for v in anti]))
labels=np.array(labels)   # nL x |anti|
subs=list(itertools.combinations(range(D),r)); subsA=np.array(subs)
ind=np.zeros((len(subs),D),dtype=np.int8)
for i,I in enumerate(subs): ind[i,list(I)]=1
# E[I,a] = c_I(a) = #{x in I: x^a in I}
E=np.zeros((len(subs),D))
for a in range(1,D):
    perm=np.arange(D)^a
    E[:,a]=(ind*ind[:,perm]).sum(axis=1)
def best_classical(y):
    best=-1e18; arg=None
    for li in range(labels.shape[0]):
        Y=np.bincount(labels[li],weights=y,minlength=D)
        sc=E@Y
        k=int(np.argmax(sc))
        if sc[k]>best: best=sc[k]; arg=(li,k)
    li,k=arg
    col=E[k][labels[li]]
    return best,col
def profile(V):
    C=np.einsum('ia,wij,jb->wab',V,Wanti,V)
    return (C**2).sum(axis=(1,2))
rng2=np.random.default_rng(0); nbad=0
for tr in range(ntr):
    if mode=='rand':
        V,_=np.linalg.qr(rng2.normal(size=(D,r)))
    else:
        T,_=np.linalg.qr(rng2.normal(size=(D//2,r//2))); V=np.kron(T,np.eye(2))
    b=profile(V)
    cols=[best_classical(rng2.normal(size=len(anti)))[1] for _ in range(5)]
    status='?'
    for rounds in range(400):
        A=np.array(cols)   # m x |anti|
        # variables y (free, |y|<=1), t ; maximise t s.t. <y,b> - <y,A_i> >= t
        m=A.shape[0]; nv=len(anti)+1
        cobj=np.zeros(nv); cobj[-1]=-1
        Aub=np.hstack([A-b[None,:],np.ones((m,1))]); bub=np.zeros(m)
        res=linprog(cobj,A_ub=Aub,b_ub=bub,bounds=[(-1,1)]*len(anti)+[(None,None)],method='highs')
        y=res.x[:-1]; t=res.x[-1]
        if t<1e-7: status='IN HULL'; break
        best,col=best_classical(y)
        margin=y@b-best
        if margin>1e-7: status='SEPARATED margin %.4g'%margin; nbad+=1; break
        cols.append(col)
    print(tr,status,'rounds',rounds,flush=True)
print('not in hull:',nbad,'of',ntr)
