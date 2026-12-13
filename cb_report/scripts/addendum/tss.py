# LP relaxation "TSS": q >= 0 totally symmetric 4-tensor on [D]^4 with sum_l q(i,j,k,l)=1 for all (i,j,k);
# maximise corner sum over the first r indices.  Symmetry-reduced over S_r x S_{D-r}.
import itertools, sys, numpy as np
from math import factorial, comb
from scipy.optimize import linprog
def parts(n,maxp=None):
    if maxp is None: maxp=n
    if n==0: yield (); return
    for k in range(min(n,maxp),0,-1):
        for p in parts(n-k,k): yield (k,)+p
def count_ordered(alpha,nA):
    # number of ordered tuples in A^{|alpha|} with multiplicity pattern alpha
    L=len(alpha)
    if L>nA: return 0
    from collections import Counter
    c=Counter(alpha); ways=1
    # choose distinct elements for parts: nA!/(nA-L)! / prod(mult of equal parts)!
    ways=factorial(nA)//factorial(nA-L)
    for v in c.values(): ways//=factorial(v)
    s=sum(alpha); mult=factorial(s)
    for a in alpha: mult//=factorial(a)
    return ways*mult
def E(r):
    return sum(1 for x in itertools.product(range(r),repeat=3) if (x[0]^x[1]^x[2])<r)
def tss(D,r,verbose=False):
    nA,nB=r,D-r
    var=[]
    for s in range(5):
        for a in parts(s):
            for b in parts(4-s):
                if len(a)<=nA and len(b)<=nB: var.append((a,b))
    idx={v:i for i,v in enumerate(var)}
    Aeq=[];beq=[]
    for s in range(4):
        for a in parts(s):
            for b in parts(3-s):
                if len(a)>nA or len(b)>nB: continue
                row=np.zeros(len(var))
                # l = existing A element
                for i in range(len(a)):
                    a2=tuple(sorted(a[:i]+(a[i]+1,)+a[i+1:],reverse=True)); row[idx[(a2,b)]]+=1
                for i in range(len(b)):
                    b2=tuple(sorted(b[:i]+(b[i]+1,)+b[i+1:],reverse=True)); row[idx[(a,b2)]]+=1
                if nA-len(a)>0:
                    a2=tuple(sorted(a+(1,),reverse=True)); row[idx[(a2,b)]]+=nA-len(a)
                if nB-len(b)>0:
                    b2=tuple(sorted(b+(1,),reverse=True)); row[idx[(a,b2)]]+=nB-len(b)
                Aeq.append(row); beq.append(1.0)
    c=np.zeros(len(var))
    for a in parts(4):
        if len(a)<=nA: c[idx[(a,())]]=count_ordered(a,nA)
    res=linprog(-c,A_eq=np.array(Aeq),b_eq=np.array(beq),bounds=[(0,None)]*len(var),method='highs')
    if verbose:
        for v,x in zip(var,res.x):
            if x>1e-9: print('   q',v,'=',round(x,6))
    return -res.fun
if __name__=='__main__':
    for D in [8,16,32,64]:
        out=[]
        for r in range(2,min(D,17)):
            v=tss(D,r); out.append((r,round(v,4),E(r)))
        print('D',D,' (r, TSS, E(r)):',out)
