# exact certificates for the classes where rounding failed: solve the tight system exactly with sympy
import itertools, numpy as np, sys, ast
from fractions import Fraction as Fr
from scipy.optimize import linprog
import sympy as sp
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
def Ncl(rs):
    cnt=0
    for s,a,b,c in itertools.product(range(D),repeat=4):
        if all((s^(e[0]*a)^(e[1]*b)^(e[2]*c))<rs[t] for t,e in enumerate(eps)): cnt+=1
    return cnt
full=frozenset(range(8))
reps=[ast.literal_eval(l.strip()) for l in open('lp2_fail.txt')]
nok=0
for rs in reps:
    p=[Fr(r,D) for r in rs]
    rowsQ=[];bq=[]
    for S in indS:
        rowsQ.append([Fr(int(x)) for x in INDS[S]]); v=Fr(1)
        for i in S: v*=p[i]
        bq.append(v)
    for pi,v in pp:
        i1=INDS[pi|{v}]; i2=INDS[pi]
        rowsQ.append([Fr(int(a))-p[v]*int(b) for a,b in zip(i1,i2)]); bq.append(Fr(0))
    A=np.array([[float(x) for x in r] for r in rowsQ]); bf=np.array([float(x) for x in bq])
    N=Ncl(rs); c=INDS[full].astype(float)
    res=linprog(bf,A_ub=-A.T,b_ub=-c,bounds=(None,None),method='highs-ds')
    y=res.x; slack=A.T@y-c
    tight=[o for o in range(256) if abs(slack[o])<1e-7]
    supp=[k for k in range(len(y)) if abs(y[k])>1e-9]
    M=sp.Matrix([[sp.Rational(rowsQ[k][o].numerator,rowsQ[k][o].denominator) for k in supp] for o in tight])
    rhs=sp.Matrix([1 if o==255 else 0 for o in tight])
    try:
        sol,params=M.gauss_jordan_solve(rhs)
    except Exception as e:
        print(rs,'exact solve failed',e,flush=True); continue
    # choose free parameters to match the float solution as well as possible: set them from float y via least squares rounding
    if len(params)>0:
        # express sol = s0 + sum t_i v_i ; fit t to float y by least squares, then rationalise t
        s0=sol.subs({t:0 for t in params})
        V=[(sol.subs({t:(1 if t==tt else 0) for t in params})-s0) for tt in params]
        Vf=np.array([[float(x) for x in v] for v in V]).T; r0=np.array([float(x) for x in s0])
        tf=np.linalg.lstsq(Vf,np.array([y[k] for k in supp])-r0,rcond=None)[0]
        tq=[sp.Rational(Fr(float(t)).limit_denominator(4096)) for t in tf]
        sol=s0
        for t,v in zip(tq,V): sol=sol+t*v
    yq=[Fr(0)]*len(y)
    for k,v in zip(supp,sol): yq[k]=Fr(int(v.p),int(v.q))
    val=sum(a*b for a,b in zip(yq,bq))
    good=(val==Fr(N,D**4))
    if good:
        for o in range(256):
            tot=sum(yq[k]*rowsQ[k][o] for k in supp)
            if tot<(1 if o==255 else 0): good=False;break
    print(rs,'N=',N,'exact certificate:',good,flush=True); nok+=good
print('exactly certified',nok,'of',len(reps))
