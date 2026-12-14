# Abstract inductive step for (K2): variables y_L>=0 (L subset of [4]), constraints Y_K=sum_{L<=K} y_L <= floor((d0+|K|)/4), y_[4]<=1.
# objective Phi = prod c^2 + sum_L prod_{k in L} s_k^2 y_L + 2 prod(c s) sqrt(y_[4]);   claim Phi <= floor((d0+4)/4)
import numpy as np, itertools
from scipy.optimize import linprog
subs=[frozenset(c) for k in range(5) for c in itertools.combinations(range(4),k)]
idx={L:i for i,L in enumerate(subs)}
full=frozenset(range(4))
def maxphi(th,d0,ngrid=21):
    c=np.cos(th); s=np.sin(th)
    w=np.array([np.prod([s[k]**2 for k in L]) for L in subs])
    A=[];b=[]
    for K in subs:
        row=np.zeros(16)
        for L in subs:
            if L<=K: row[idx[L]]=1
        A.append(row); b.append((d0+len(K))//4)
    A=np.array(A); b=np.array(b,float)
    best=-1
    for y4 in np.linspace(0,1,ngrid):
        bounds=[(0,None)]*16; bounds[idx[full]]=(y4,y4)
        res=linprog(-w,A_ub=A,b_ub=b,bounds=bounds,method='highs')
        if res.status!=0: continue
        val=np.prod(c**2)-res.fun+2*np.prod(c*s)*np.sqrt(y4)
        best=max(best,val)
    return best
rng=np.random.default_rng(0)
import sys
for d0 in [int(a) for a in sys.argv[1:]]:
    f=(d0+4)//4; worst=-9
    for t in range(240):
        mode=t%4
        if mode==0: th=rng.uniform(0,np.pi/2,4)
        elif mode==1: th=np.full(4,rng.uniform(0,np.pi/2))
        elif mode==2: th=rng.choice([0.05,np.pi/4,np.pi/2-0.05,0.3,1.2],4)
        else: th=np.concatenate([np.full(2,rng.uniform(0,np.pi/2)),np.full(2,rng.uniform(0,np.pi/2))])
        v=maxphi(th,d0); 
        if v-f>worst: worst=v-f; wth=th
    print('d0',d0,'rho',d0%4,'f',f,'max(Phi-f)',round(worst,6),'at',np.round(wth,3),flush=True)
