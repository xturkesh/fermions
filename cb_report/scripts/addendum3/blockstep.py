# (Block-Step) for one projector with CS angles theta: B = E*(c^2)+E*(s^2)+6T*(c^2,c^2,s^2,s^2)+8E*(cs) <= E(r) ?
import numpy as np, sys
rng=np.random.default_rng(0)
def Hm(L): return np.array([[(-1)**bin(i&j).count('1') for j in range(L)] for i in range(L)],dtype=float)
HM={L:Hm(L) for L in (1,2,4,8,16)}
def hat(s,L):
    v=np.zeros(L); s=np.sort(np.abs(s))[::-1]; v[:len(s)]=s; return HM[L]@v
def Tst(vs):
    L=1
    while L<max(len(v) for v in vs): L*=2
    p=np.ones(L)
    for v in vs: p=p*hat(v,L)
    return p.sum()/L
def Er(r): return Tst([np.ones(r)]*4)
def B(th):
    c2=np.cos(th)**2; s2=np.sin(th)**2; cs=np.cos(th)*np.sin(th)
    return Tst([c2]*4)+Tst([s2]*4)+6*Tst([c2,c2,s2,s2])+8*Tst([cs]*4)
for r in range(1,13):
    worst=0; arg=None
    for tr in range(20000):
        t=rng.integers(0,4)
        if t==0: th=rng.random(r)*np.pi/2
        elif t==1: th=rng.choice([0,np.pi/4,np.pi/2],size=r)
        elif t==2: th=rng.choice([0,np.pi/4,np.pi/2],size=r)+rng.normal(size=r)*0.05
        else: th=np.pi/4+rng.normal(size=r)*0.2
        th=np.clip(th,0,np.pi/2)
        v=B(th)/Er(r)
        if v>worst: worst=v; arg=th
    print('r',r,'max B/E(r)',worst, np.round(arg/np.pi*4,2) if worst>1+1e-9 else '',flush=True)
