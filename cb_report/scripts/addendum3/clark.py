# tests: (Z2) calE(M_even)+calE(M_odd) <= calE(M) ;  (CM) calE((A+B)/2)+calE((A-B)/2) <= (calE(A)+calE(B))/2
import numpy as np, sys
rng=np.random.default_rng(0)
def E(s):
    s=np.sort(np.abs(s))[::-1]; L=1
    while L<len(s): L*=2
    v=np.zeros(L); v[:len(s)]=s
    H=np.array([[(-1)**bin(i&j).count('1') for j in range(L)] for i in range(L)],dtype=float)
    return ((H@v)**4).sum()/L
def sv(M): return np.linalg.svd(M,compute_uv=False)
def cE(M): return E(sv(M))
def rmat(m,t):
    if t==0: return rng.normal(size=(m,m))
    if t==1:
        r=rng.integers(1,m+1); Q,_=np.linalg.qr(rng.normal(size=(m,m))); return Q[:,:r]@Q[:,:r].T
    if t==2:
        Q,_=np.linalg.qr(rng.normal(size=(m,m))); return Q@np.diag(rng.random(m)**2)@Q.T
    Q,_=np.linalg.qr(rng.normal(size=(m,m))); Q2,_=np.linalg.qr(rng.normal(size=(m,m))); return Q@np.diag(rng.random(m)**2)@Q2.T
# classical CM with vectors (diagonal matrices)
for m in (2,4,8):
    bad=0; worst=-1
    for tr in range(100000):
        a=rng.normal(size=m)*rng.random(m)**2; b=rng.normal(size=m)*rng.random(m)**2
        l=E((a+b)/2)+E((a-b)/2); r=(E(a)+E(b))/2
        if l>r*(1+1e-10): bad+=1; worst=max(worst,l/r)
    print('classical CM m',m,'viol',bad,'worst',worst,flush=True)
for m in (2,4,8):
    bad=0; worst=-1
    for tr in range(20000):
        A=rmat(m,rng.integers(0,4)); B=rmat(m,rng.integers(0,4))*rng.random()*2
        l=cE((A+B)/2)+cE((A-B)/2); r=(cE(A)+cE(B))/2
        if l>r*(1+1e-10): bad+=1; worst=max(worst,l/r)
    print('matrix CM m',m,'viol',bad,'worst',worst,flush=True)
for m in (2,4,6,8):
    for d1 in range(1,m//2+1):
        bad=0; worst=-1
        for tr in range(10000):
            M=rmat(m,rng.integers(0,4)); S=np.diag([1.]*d1+[-1.]*(m-d1))
            Me=(M+S@M@S)/2; Mo=(M-S@M@S)/2
            l=cE(Me)+cE(Mo); r=cE(M)
            if l>r*(1+1e-10): bad+=1; worst=max(worst,l/r)
        print('Z2 split m',m,'d1',d1,'viol',bad,'worst',worst,flush=True)
