# LP3: (i) product marginals on independent sets, (ii) plane+point factorization,
# (iii') for every plane and every in/out pattern: prob <= classical plane count for ranks (r or D-r)  [= plane-level conjecture PL4]
import sys, itertools, numpy as np
from scipy.optimize import linprog
n=int(sys.argv[1]); D=2**n; ntr=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
rng=np.random.default_rng(seed)
eps=list(itertools.product((0,1),repeat=3))
RM=[tuple((a0+a1*e[0]+a2*e[1]+a3*e[2])%2 for e in eps) for a0,a1,a2,a3 in itertools.product((0,1),repeat=4)]
planes=[tuple(i for i in range(8) if c[i]) for c in RM if sum(c)==4]
pset=[frozenset(p) for p in planes]
def indep(S):
    S=frozenset(S)
    return len(S)<=3 or (len(S)==4 and S not in pset)
subsets=[frozenset(s) for k in range(9) for s in itertools.combinations(range(8),k)]
omegas=np.array(list(itertools.product((0,1),repeat=8)))
def ind(S):
    v=np.ones(len(omegas))
    for i in S: v*=omegas[:,i]
    return v
INDS={S:ind(S) for S in subsets}
# classical counts via Walsh-type DP: number of words of C_n in boxes
segs=np.array([[1 if x<r else 0 for x in range(D)] for r in range(D+1)])
def Ncube(rs):
    f=[segs[r] for r in rs]
    tot=0
    idx=np.arange(D)
    # sum over s,a,b,c: use convolution structure: for fixed (a,b): g(s,c)=...; brute force vectorized over s,c
    S,Cc=np.meshgrid(idx,idx,indexing='ij')
    for a in range(D):
        for b in range(D):
            p=np.ones((D,D),dtype=np.int64)
            for t,e in enumerate(eps):
                p*=f[t][S^(e[0]*a)^(e[1]*b)^(e[2]*Cc)]
            tot+=p.sum()
    return int(tot)
def xorconv(f,g):
    return np.array([np.sum(f*g[np.arange(D)^a]) for a in range(D)])
def Nplane(rhos):
    f=[segs[r] for r in rhos]
    return int(np.sum(xorconv(f[0],f[1])*xorconv(f[2],f[3])))
def lp(rs):
    p=[r/D for r in rs]
    Aeq=[];beq=[];Aub=[];bub=[]
    for S in subsets:
        if indep(S):
            Aeq.append(INDS[S]); beq.append(np.prod([p[i] for i in S]))
    for pi in planes:
        fs=frozenset(pi)
        for v in range(8):
            if v in fs: continue
            Aeq.append(INDS[fs|{v}]-p[v]*INDS[fs]); beq.append(0.0)
        for sig in itertools.product((0,1),repeat=4):
            vec=np.ones(len(omegas))
            for i,s in zip(pi,sig): vec*=(omegas[:,i] if s else 1-omegas[:,i])
            rho=[rs[i] if s else D-rs[i] for i,s in zip(pi,sig)]
            Aub.append(vec); bub.append(Nplane(rho)/D**3)
    c=-INDS[frozenset(range(8))]
    res=linprog(c,A_eq=np.array(Aeq),b_eq=np.array(beq),A_ub=np.array(Aub),b_ub=np.array(bub),bounds=(0,None),method='highs')
    return -res.fun if res.status==0 else None
tests=[tuple([r]*8) for r in range(1,D+1)]
for t in range(ntr): tests.append(tuple(int(x) for x in rng.integers(1,D+1,size=8)))
bad=0; worst=0
for rs in tests:
    v=lp(rs); N=Ncube(rs)
    if v is None: print(rs,'LP infeasible?!',flush=True); continue
    gap=v*D**4-N
    if gap>1e-6*max(1,N):
        bad+=1; worst=max(worst,gap)
        if bad<=12: print('ranks',rs,' LP*D^4=%.4f'%(v*D**4),' N=',N,flush=True)
    elif gap<-1e-6*max(1,N): print('ranks',rs,'LP below classical?!',v*D**4,N,flush=True)
print('n',n,': tested',len(tests),' not tight:',bad,' worst gap',worst,flush=True)
