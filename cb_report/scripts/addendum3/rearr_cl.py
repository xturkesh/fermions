# classical test: T(A1,A2,A3,A4)=#{a1+a2+a3+a4=0} <= T(initial segments)?  in F_2^n
import numpy as np, itertools, sys
rng=np.random.default_rng(1)
def wht(v):
    v=v.astype(float).copy(); h=1; n=len(v)
    while h<n:
        for i in range(0,n,2*h):
            a=v[i:i+h].copy(); b=v[i+h:i+2*h].copy(); v[i:i+h]=a+b; v[i+h:i+2*h]=a-b
        h*=2
    return v
def T(fs):
    D=len(fs[0]); p=np.ones(D)
    for f in fs: p=p*wht(f)
    return p.sum()/D
for n in (2,3,4):
    D=2**n; worst=0; cnt=0
    for trial in range(40000):
        sizes=rng.integers(1,D+1,size=4)
        fs=[]; gs=[]
        for m in sizes:
            f=np.zeros(D); f[rng.choice(D,m,replace=False)]=1; fs.append(f)
            g=np.zeros(D); g[:m]=1; gs.append(g)
        d=T(fs)-T(gs)
        if d>1e-9:
            cnt+=1
            if d>worst: worst=d; print('VIOL n',n,sizes,[np.nonzero(f)[0].tolist() for f in fs],T(fs),T(gs))
    print('n',n,'violations',cnt,'worst',worst)
# weighted version
for n in (2,3):
    D=2**n; cnt=0
    for trial in range(40000):
        fs=[rng.random(D)**rng.integers(1,4) for _ in range(4)]
        gs=[np.sort(f)[::-1] for f in fs]
        if T(fs)-T(gs)>1e-9: cnt+=1
    print('weighted n',n,'violations',cnt)
