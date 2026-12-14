# Sanity checks for the K-operator framework (third addendum).
import numpy as np, itertools
rng=np.random.default_rng(7)
I2=np.eye(2); X=np.array([[0,1],[1,0.]]); Z=np.diag([1.,-1]); Yp=1j*X@Z
def kron(*ms):
    o=np.eye(1)
    for m in ms: o=np.kron(o,m)
    return o
def cpaulis(n):   # complex Hermitian Paulis
    return [kron(*c) for c in itertools.product([I2,X,Yp,Z],repeat=n)]
def rpaulis(n):   # real Paulis X^a Z^b
    return [kron(*c) for c in itertools.product([I2,X,Z,X@Z],repeat=n)]
def stab_purity(psi,nq):
    return sum(abs(np.vdot(psi,P@psi))**4 for P in cpaulis(nq))/2**nq
def classical(mu,D):
    y=np.zeros(D); y[:len(mu)]=np.sort(mu)[::-1]
    return np.array([[sum(y[x]*y[x^a]*y[x^b]*y[x^a^b] for x in range(D)) for b in range(D)] for a in range(D)])
ok=True
for n in (1,2):
    D=2**n; CP=cpaulis(n); RP=rpaulis(n)
    Q=sum(kron(P,P,P,P) for P in CP)/D**2
    assert np.allclose(Q@Q,Q) and abs(np.trace(Q).real-D*D)<1e-9
    for kind in ('real','cplx'):
        for trial in range(3):
            mu=rng.random(D); mu/=np.linalg.norm(mu)
            if kind=='real': U,_=np.linalg.qr(rng.normal(size=(D,D)))
            else: U,_=np.linalg.qr(rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)))
            Y=U@np.diag(mu)@U.conj().T
            Y4=kron(Y,Y,Y,Y)
            Kfull=Q@Y4@Q
            ev_full=np.sort(np.linalg.eigvalsh((Kfull+Kfull.conj().T)/2))[::-1][:D*D]
            t=np.array([[np.trace(V.conj().T@Y@W@Y.T)/D for W in RP] for V in RP])
            K=t*t
            ev=np.sort(np.linalg.eigvalsh((K+K.conj().T)/2))[::-1]
            c1=np.allclose(ev_full,ev,atol=1e-10)                       # K = Q Y^4 Q in Bell-pair basis
            plane=sum((np.trace(Y@P).real)**4 for P in CP)/D**2
            c2=abs(np.trace(K).real-plane)<1e-10                         # Tr K = D^-2 sum Tr(YP)^4
            psi=Y.reshape(-1)                                            # vec(Y) on 2n qubits
            F=stab_purity(psi,2*n)
            c3=abs(D**2*np.trace(K@K.conj().T).real-F)<1e-10             # F = D^2 Tr K^2
            c4=ev[0]<=np.sum(mu**4)/D+1e-12                              # Thm B
            # Thm C: K <= diag(beta_{Y^2}(V)/D)
            Y2=Y@Y; beta=np.array([np.trace(V.conj().T@Y2@V@Y2.T).real for V in RP])
            c5=np.linalg.eigvalsh(np.diag(beta/D)-(K+K.conj().T)/2)[0]>-1e-12
            # Thm D: block on antisymmetric V has eigenvalues <= 2 m_1(mu^2)/D
            anti=[i for i,V in enumerate(RP) if np.allclose(V.T,-V)]
            lam=np.sort(mu**2)[::-1]; m1=sum(lam[2*i]*lam[2*i+1] for i in range(D//2))
            Ka=K[np.ix_(anti,anti)]
            offblock=np.abs(K[np.ix_(anti,[i for i in range(D*D) if i not in anti])]).max()
            c6=(np.linalg.eigvalsh((Ka+Ka.conj().T)/2)[-1]<=2*m1/D+1e-12) and offblock<1e-12
            ok&=all([c1,c2,c3,c4,c5,c6])
            print(n,kind,trial,'K=QY4Q:',c1,'TrK=plane:',c2,'F=D^2TrK^2:',c3,'top<=TrY^4/D:',c4,'K<=D_pi:',c5,'odd block:',c6)
    # classical values
    mu=rng.random(D); mu/=np.linalg.norm(mu); c=classical(mu,D)
    psi=np.zeros(D*D); 
    for i,m in enumerate(np.sort(mu)[::-1]): psi[i*D+i]=m
    cg=abs(stab_purity(psi,2*n)-np.sum(c**2))<1e-10
    Yd=np.diag(np.sort(mu)[::-1]); t=np.array([[np.trace(V.T@Yd@W@Yd)/D for W in RP] for V in RP])
    cs=np.allclose(np.sort(np.linalg.eigvalsh(t*t)),np.sort(c.reshape(-1))/D)
    ok&=cg and cs
    print(n,'g=sum c^2:',cg,' classical spectrum = c(a,b)/D:',cs)
print('ALL PASS' if ok else 'SOME FAIL')
