# (Step): 8*sum_w E(sigma(M_w)) <= E(sigma(M)),  M = sum_w w (x) M_w on C^2 (x) C^d
import numpy as np, sys
rng=np.random.default_rng(0)
def E(s):
    s=np.sort(np.abs(s))[::-1]; L=1
    while L<len(s): L*=2
    v=np.zeros(L); v[:len(s)]=s
    H=np.array([[(-1)**bin(i&j).count('1') for j in range(L)] for i in range(L)],dtype=float)
    return ((H@v)**4).sum()/L
def comps(M,d):
    A00=M[:d,:d]; A01=M[:d,d:]; A10=M[d:,:d]; A11=M[d:,d:]
    return [(A00+A11)/2,(A00-A11)/2,(A01+A10)/2,(A01-A10)/2]
def sv(M): return np.linalg.svd(M,compute_uv=False)
for d in (1,2,3,4,8):
    worst=-1e9; bad=0
    for tr in range(20000):
        t=rng.integers(0,4)
        if t==0: M=rng.normal(size=(2*d,2*d))
        elif t==1:
            r=rng.integers(1,2*d+1); Q,_=np.linalg.qr(rng.normal(size=(2*d,2*d))); M=Q[:,:r]@Q[:,:r].T
        elif t==2:
            r=rng.integers(1,2*d+1); Q,_=np.linalg.qr(rng.normal(size=(2*d,2*d))); Q2,_=np.linalg.qr(rng.normal(size=(2*d,2*d))); M=Q[:,:r]@Q2[:,:r].T
        else:
            Q,_=np.linalg.qr(rng.normal(size=(2*d,2*d))); M=Q@np.diag(rng.random(2*d)**2)@Q.T
        lhs=8*sum(E(sv(c)) for c in comps(M,d)); rhs=E(sv(M))
        rel=(lhs-rhs)/rhs
        if rel>1e-9: bad+=1
        if rel>worst: worst=rel
    print('d',d,'violations',bad,'worst rel',worst,flush=True)
