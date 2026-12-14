# LP relaxation: two-outcome (in/out) distribution mu on {0,1}^8 of the cube state.
# constraints: (i) E[x_S]=prod p for independent S; (ii) E[x_pi x_v]=p_v E[x_pi]; (iii) E[x_pi]<=classical plane value (optional)
# objective: max mu(1^8); compare with N_n(r)/D^4.
import sys, itertools, numpy as np
from scipy.optimize import linprog
n=int(sys.argv[1]); D=2**n; ntr=int(sys.argv[2]); useplane=int(sys.argv[3]) if len(sys.argv)>3 else 1
rng=np.random.default_rng(1)
eps=list(itertools.product((0,1),repeat=3))
RM=[tuple((a0+a1*e[0]+a2*e[1]+a3*e[2])%2 for e in eps) for a0,a1,a2,a3 in itertools.product((0,1),repeat=4)]
planes=[frozenset(i for i in range(8) if c[i]) for c in RM if sum(c)==4]
def indep(S):
    S=frozenset(S)
    if len(S)<=3: return True
    if len(S)==4: return S not in planes
    return False
subsets=[frozenset(s) for k in range(9) for s in itertools.combinations(range(8),k)]
omegas=list(itertools.product((0,1),repeat=8))
def ind(S): return np.array([1.0 if all(w[i] for i in S) else 0.0 for w in omegas])
INDS={S:ind(S) for S in subsets}
def Ncl(rs,T=None):
    # number of codewords of C_n with X_eps<r_eps (for eps in T; default all)
    cnt=0
    for s,a,b,c in itertools.product(range(D),repeat=4):
        ok=True
        for t,e in enumerate(eps):
            if T is not None and t not in T: continue
            if (s^(e[0]*a)^(e[1]*b)^(e[2]*c))>=rs[t]: ok=False;break
        cnt+=ok
    return cnt
def lp(rs):
    p=[r/D for r in rs]
    Aeq=[];beq=[];Aub=[];bub=[]
    for S in subsets:
        if indep(S):
            Aeq.append(INDS[S]); beq.append(np.prod([p[i] for i in S]))
    for pi in planes:
        for v in range(8):
            if v in pi: continue
            Aeq.append(INDS[pi|{v}]-p[v]*INDS[pi]); beq.append(0.0)
        if useplane:
            Aub.append(INDS[pi]); bub.append(Ncl(rs,pi)/D**4)
    c=-INDS[frozenset(range(8))]
    res=linprog(c,A_eq=np.array(Aeq),b_eq=np.array(beq),A_ub=np.array(Aub) if Aub else None,b_ub=np.array(bub) if bub else None,bounds=(0,None),method='highs')
    return -res.fun if res.status==0 else None
tests=[tuple([r]*8) for r in range(1,D+1)]
for t in range(ntr): tests.append(tuple(int(x) for x in rng.integers(1,D+1,size=8)))
bad=0; worst=0
for rs in tests:
    v=lp(rs); N=Ncl(rs)
    if v is None: print(rs,'LP infeasible?!'); continue
    gap=v*D**4-N
    if gap>1e-6:
        bad+=1; worst=max(worst,gap)
        if bad<=12: print('ranks',rs,' LP*D^4=%.4f'%(v*D**4),' N=',N)
    elif gap<-1e-6: print('ranks',rs,'LP below classical?!',v*D**4,N)
print('n',n,'useplane',useplane,': tested',len(tests),' not tight:',bad,' worst gap',worst)
