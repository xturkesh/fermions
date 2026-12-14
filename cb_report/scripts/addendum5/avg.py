import numpy as np, itertools, sys
from scipy.linalg import expm
from scipy.optimize import minimize
P1=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.0+0j]])
        for i in idx: M=np.kron(M,P1[i])
        out.append(M)
    return np.array(out)
def setup(n):
    W=paulis(n); D=2**n
    comm=np.zeros((len(W),len(W)))
    for k in range(len(W)):
        for l in range(len(W)):
            comm[k,l]=1.0 if np.allclose(W[k]@W[l],W[l]@W[k]) else 0.0
    return W,comm,D
def forms(X,W,comm,D):
    XW=np.einsum('ij,kjl->kil',X,W)
    x=np.einsum('kij,lji->kl',XW,XW).real
    y=np.einsum('kij,lji->kl',XW,W).real
    G=(x**4).sum()/D**2
    F7=(comm*x**3*y).sum()/D**2
    return G,F7
def herm(theta,D):
    A=theta[:D*D].reshape(D,D)
    H=np.triu(A,1); H=H+H.T+np.diag(np.diag(A))
    B=np.tril(A,-1); K=B-B.T
    return H+1j*K
def run(n,trials,seed,mode):
    rng=np.random.default_rng(seed)
    W,comm,D=setup(n)
    worst=(1e9,None); worstcb=1e9; worst7=1e9
    for t in range(trials):
        kind=rng.integers(0,5)
        if kind==0: mu=np.sort(rng.random(D))[::-1]
        elif kind==1: mu=np.sort(rng.random(D)**4)[::-1]
        elif kind==2:
            r=rng.integers(1,D+1); mu=np.zeros(D); mu[:r]=1.0+0.2*rng.random(r)*(rng.random()<0.5); mu=np.sort(mu)[::-1]
        elif kind==3: mu=np.sort(1.0+0.3*rng.random(D))[::-1]
        else:
            r=rng.integers(1,D+1); mu=np.zeros(D); mu[:r]=np.sort(rng.random(r))[::-1]
        mu=mu/np.linalg.norm(mu)
        Dm=np.diag(mu).astype(complex)
        g,f7c=forms(Dm,W,comm,D)
        tr=mu.sum()
        def val(theta):
            U=expm(1j*herm(theta,D))
            X=U@Dm@U.conj().T
            G,F7=forms(X,W,comm,D)
            return (D*(g-G)-tr*(f7c-F7))/(D*g), (g-G)/g, (f7c-F7)/f7c
        th=rng.normal(size=D*D)*rng.choice([0.05,0.3,1.0,3.0])
        if mode=='opt':
            res=minimize(lambda th: val(th)[0],th,method='BFGS',options={'maxiter':60})
            th=res.x
        a,cb,d7=val(th)
        if a<worst[0]: worst=(a,mu.copy())
        worstcb=min(worstcb,cb); worst7=min(worst7,d7)
    print("n=%d mode=%s trials=%d  min AVG=%.3e  min CBdef=%.3e  min D7def=%.3e"%(n,mode,trials,worst[0],worstcb,worst7))
    print("   worst mu:",np.round(worst[1],4))
if __name__=="__main__":
    n=int(sys.argv[1]); trials=int(sys.argv[2]); seed=int(sys.argv[3]); mode=sys.argv[4]
    run(n,trials,seed,mode)
