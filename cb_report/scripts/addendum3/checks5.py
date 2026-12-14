# Sanity checks for the statements of the third addendum (part 1): convolution picture, first threshold, monotonicity.
import numpy as np, itertools
rng=np.random.default_rng(7)
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.]); Yp=1j*X@Z
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,Yp,Z][i])
        out.append(M)
    return np.array(out)
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
def proj(D,r):
    U=haar(D); return U[:,:r]@U[:,:r].conj().T
def xorconv(f,g):
    D=len(f); return np.array([sum(f[x]*g[x^a] for x in range(D)) for a in range(D)])
ok=True
for n in (2,3):
    D=2**n; Ps=paulis(n)
    comm=np.array([[1 if np.allclose(P@Q,Q@P) else -1 for Q in Ps] for P in Ps])
    # (1) G(A) = D^{-1} sum_V Tr(A V) V^{x3} is an anti-homomorphism (checked on matrix elements for n=2 only: D^3=64)
    if n==2:
        V3=np.array([np.kron(np.kron(P,P),P) for P in Ps])
        def G(A): return sum(np.trace(A@P)*V for P,V in zip(Ps,V3))/D
        A=haar(D)@np.diag(rng.random(D))@haar(D); B=haar(D)@np.diag(rng.random(D))@haar(D)
        e1=np.linalg.norm(G(A)@G(B)-G(B@A)); e2=np.linalg.norm(G(np.eye(D))-np.eye(D**3))
        P4=proj(D,3); GP=G(P4); e3=np.linalg.norm(GP@GP-GP); rk=round(np.trace(GP).real)
        print('n=2 anti-homomorphism err',e1,' unital err',e2,' G(P) projector err',e3,' rank',rk,'(expected r D^2 =',3*D*D,')')
        ok&=(e1<1e-9 and e2<1e-9 and e3<1e-9 and rk==3*D*D)
    # (2) convolution: omega = D^{-1} sum_V chi1 chi2 chi3 V = sum_W q23(W) W rho1 W^+, q23(W)=D^{-1}Tr(rho2 W rho3 W^+); PSD; CM3
    worst=-1
    for t in range(60):
        r=rng.integers(1,D+1,size=3)
        if t%2==0: R=[proj(D,rk) for rk in r]; spec=[np.array([1.0]*rk+[0.0]*(D-rk)) for rk in r]
        else:
            spec=[np.sort(rng.random(D))[::-1] for _ in range(3)]; R=[]
            for s in spec:
                U=haar(D); R.append((U*s)@U.conj().T)
        chi=[np.array([np.trace(Rk@P) for P in Ps]) for Rk in R]
        om=sum(chi[0][i]*chi[1][i]*chi[2][i]*Ps[i] for i in range(len(Ps)))/D
        q=np.array([np.trace(R[1]@W@R[2]@W.conj().T).real for W in Ps])/D
        om2=sum(q[i]*Ps[i]@R[0]@Ps[i].conj().T for i in range(len(Ps)))
        ev=np.sort(np.linalg.eigvalsh((om+om.conj().T)/2))[::-1]
        cl=xorconv(xorconv(spec[0],spec[1]),spec[2])
        assert np.all(np.diff(cl)<=1e-12)
        ok&=(np.linalg.norm(om-om2)<1e-8 and ev[-1]>-1e-9)
        worst=max(worst,np.max(np.cumsum(ev)-np.cumsum(cl)))
    print('n',n,'convolution = Pauli channel, PSD: ok ; CM3 worst partial-sum excess',worst)
    ok&=(worst<1e-8)
    # (3) first threshold, both profiles, complex states: sum_V (beta(V)-p1)_+ <= D(p0-p1)
    w1=-1;w2=-1
    for t in range(60):
        lam=np.sort(rng.random(D))[::-1]
        if t%3==0: k=rng.integers(1,D+1); lam=np.array([1.0]*k+[0.0]*(D-k))
        U=haar(D); rho=(U*lam)@U.conj().T
        p0=np.sum(lam**2); p1=2*np.sum(lam[0::2]*lam[1::2])
        be=np.array([np.trace(V.conj().T@rho@V@rho.T).real for V in Ps]); ga=np.array([np.trace(V.conj().T@rho@V@rho).real for V in Ps])
        w1=max(w1,np.sum(np.maximum(be-p1,0))-D*(p0-p1)); w2=max(w2,np.sum(np.maximum(ga-p1,0))-D*(p0-p1))
    print('n',n,'first threshold: worst excess transposed',w1,' non-transposed',w2); ok&=(w1<1e-9 and w2<1e-9)
print('PART1 ALL OK' if ok else 'PART1 FAILURE')
