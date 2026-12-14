# Exhaustive, exactly certified LP proof of P_m at n=2 (D=4): for every 8-tuple of ranks in {1,2,3,4}
# find a dual certificate y (rational) with  sum_k y_k A_k(omega) >= [omega=1^8] for all omega in {0,1}^8  and  sum_k y_k b_k = N_2(r)/D^4.
# Constraints used (exact properties of the cube state): (i) E[x_S]=prod_{S} p for independent S; (ii) E[x_pi x_v]=p_v E[x_pi] (plane + point).
import itertools, numpy as np, sys
from fractions import Fraction as Fr
from scipy.optimize import linprog
D=4
eps=list(itertools.product((0,1),repeat=3))
RM=[tuple((a0+a1*e[0]+a2*e[1]+a3*e[2])%2 for e in eps) for a0,a1,a2,a3 in itertools.product((0,1),repeat=4)]
planes=[frozenset(i for i in range(8) if c[i]) for c in RM if sum(c)==4]
def indep(S): return len(S)<=3 or (len(S)==4 and frozenset(S) not in planes)
subsets=[frozenset(s) for k in range(9) for s in itertools.combinations(range(8),k)]
omegas=np.array(list(itertools.product((0,1),repeat=8)),dtype=np.int64)
def ind(S):
    v=np.ones(len(omegas),dtype=np.int64)
    for i in S: v*=omegas[:,i]
    return v
INDS={S:ind(S) for S in subsets}
indS=[S for S in subsets if indep(S)]
pp=[(pi,v) for pi in planes for v in range(8) if v not in pi]
# symmetry group: affine maps of F_2^3
def affine_perms():
    perms=set()
    vecs=list(itertools.product((0,1),repeat=3))
    for cols in itertools.product(vecs,repeat=3):
        M=np.array(cols).T
        if round(abs(np.linalg.det(M)))%2==0: continue
        for t in vecs:
            perm=tuple(eps.index(tuple((M@np.array(e)+np.array(t))%2)) for e in eps)
            perms.add(perm)
    return sorted(perms)
perms=affine_perms(); print('group order',len(perms),flush=True)
alltup=np.array(list(itertools.product(range(1,D+1),repeat=8)),dtype=np.int64)
w=5**np.arange(8)[::-1]
codes=np.full(len(alltup),np.iinfo(np.int64).max)
for pm in perms:
    codes=np.minimum(codes,alltup[:,list(pm)]@w)
reps={}
for tup,cd in zip(alltup,codes):
    if cd not in reps: reps[cd]=tuple(int(x) for x in tup)
reps=sorted(set(reps.values())); print('orbit representatives:',len(reps),flush=True)
def Ncl(rs):
    cnt=0
    for s,a,b,c in itertools.product(range(D),repeat=4):
        if all((s^(e[0]*a)^(e[1]*b)^(e[2]*c))<rs[t] for t,e in enumerate(eps)): cnt+=1
    return cnt
full=frozenset(range(8))
nfail=0; nexact=0
for rs in reps:
    p=[Fr(r,D) for r in rs]; pf=[float(x) for x in p]
    A=[];bq=[]
    for S in indS:
        A.append(INDS[S].astype(float)); 
        v=Fr(1)
        for i in S: v*=p[i]
        bq.append(v)
    for pi,v in pp:
        A.append(INDS[pi|{v}]-pf[v]*INDS[pi]); bq.append(Fr(0))
    A=np.array(A); bf=np.array([float(x) for x in bq])
    N=Ncl(rs)
    # dual LP: min b.y  s.t. A^T y >= c  (y free)
    c=INDS[full].astype(float)
    res=linprog(bf,A_ub=-A.T,b_ub=-c,bounds=(None,None),method='highs-ds')
    if res.status!=0: print(rs,'dual LP failed',res.message); nfail+=1; continue
    if abs(res.fun*D**4-N)>1e-6: print(rs,'NOT TIGHT: LP',res.fun*D**4,'N',N,flush=True); nfail+=1; continue
    # exact verification of a rationalised certificate
    ok=False
    for den in (2**10,3*2**10,5*3*2**12,10**6):
        y=[Fr(float(v)).limit_denominator(den) for v in res.x]
        val=sum(yy*bb for yy,bb in zip(y,bq))
        if val!=Fr(N,D**4): continue
        good=True
        # exact pointwise check
        rowsS=[INDS[S] for S in indS]
        tot=[Fr(0)]*len(omegas)
        k=0
        for S in indS:
            if y[k]!=0:
                iv=INDS[S]
                for o in np.nonzero(iv)[0]: tot[o]+=y[k]
            k+=1
        for pi,v in pp:
            if y[k]!=0:
                i1=INDS[pi|{v}]; i2=INDS[pi]
                for o in np.nonzero(i2)[0]: tot[o]+=y[k]*(int(i1[o])-p[v])
            k+=1
        cidx=len(omegas)-1
        for o in range(len(omegas)):
            if tot[o]<(1 if o==cidx else 0): good=False;break
        if good: ok=True;break
    if ok: nexact+=1
    else: print(rs,'float-tight but exact certificate not obtained by rounding',flush=True); nfail+=1
print('classes',len(reps),' exactly certified',nexact,' failures',nfail,flush=True)
