# test majorization: (Tr(W rho)^2)_W  majorized by (lambda_hat(b)^2)_b ?   and p-norm versions
import numpy as np, sys
rng=np.random.default_rng(0)
def paulis(n):
    X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); out=[]
    for a in range(2**n):
        for b in range(2**n):
            W=np.eye(1)
            for j in range(n):
                w=np.linalg.matrix_power(X,(a>>j)&1)@np.linalg.matrix_power(Z,(b>>j)&1); W=np.kron(W,w)
            out.append(W)
    return np.stack(out)
for n in (1,2,3):
    D=2**n; Ws=paulis(n); H=np.array([[(-1)**bin(i&j).count('1') for j in range(D)] for i in range(D)],dtype=float)
    bad=0; badp={3:0,6:0,8:0}; worst=0
    for tr in range(4000):
        t=rng.integers(0,3)
        Q,_=np.linalg.qr(rng.normal(size=(D,D)))
        if t==0: lam=np.sort(rng.random(D))[::-1]
        elif t==1: lam=np.zeros(D); lam[:rng.integers(1,D+1)]=1
        else: lam=np.sort(rng.random(D)**3)[::-1]
        rho=Q@np.diag(lam)@Q.T
        tw=np.sort(np.einsum('wij,ji->w',Ws,rho)**2)[::-1]
        tb=np.sort((H@lam)**2)[::-1]
        cs1=np.cumsum(tw)[:D]; cs2=np.cumsum(tb)
        d=(cs1-cs2).max()
        if d>1e-9: bad+=1; worst=max(worst,d/cs2[-1])
        for p in badp:
            if (tw**(p/2)).sum()>(tb**(p/2)).sum()*(1+1e-10): badp[p]+=1
    print('n',n,'majorization violations',bad,'worst rel',worst,'p-norm violations',badp,flush=True)
