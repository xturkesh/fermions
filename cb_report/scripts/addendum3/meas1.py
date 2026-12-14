# Test: strong monotonicity bound via one Pauli measurement at 1+1 qubits.
# G_meas(psi) = min_P sum_pm p_pm F(psi_pm);  compare with F(psi) and g(mu).
import numpy as np, itertools
rng=np.random.default_rng(0)
I=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); Yp=1j*X@Z
P1=[I,X,Yp,Z]
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1]])
        for i in idx: M=np.kron(M,P1[i])
        out.append(M)
    return out
def F(psi,Ps):
    d=len(psi); nrm=np.vdot(psi,psi).real
    return sum((np.vdot(psi,P@psi).real/nrm)**4 for P in Ps)/d
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
Ps=paulis(2)
worst=-1; viol=0
for trial in range(3000):
    phi=rng.uniform(0,np.pi/4); mu=np.array([np.cos(phi),np.sin(phi)])
    g=F(np.array([mu[0],0,0,mu[1]]),Ps)
    U=haar(2); V=haar(2)
    psi=np.kron(U,V)@np.array([mu[0],0,0,mu[1]])
    Fp=F(psi,Ps)
    best=9
    for P in Ps[1:]:
        tot=0
        for s in (1,-1):
            pr=(np.eye(4)+s*P)/2; v=pr@psi; p=np.vdot(v,v).real
            if p>1e-14: tot+=p*F(v,Ps)
        assert tot>=Fp-1e-10
        best=min(best,tot)
    worst=max(worst,best-g)
    if best>g+1e-9: viol+=1
print('violations of G_meas<=g:',viol,'of 3000; worst G_meas-g =',worst)
