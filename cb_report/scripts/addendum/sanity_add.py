import numpy as np, itertools
rng=np.random.default_rng(7)
I2=np.eye(2); X=np.array([[0,1],[1,0]],dtype=complex); Yp=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.]).astype(complex)
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,Yp,Z][i])
        out.append(M)
    return out
def haar(D):
    A=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)); q,r=np.linalg.qr(A); return q*(np.diag(r)/abs(np.diag(r)))
def Gfun(Y,P):
    D=Y.shape[0]; T=np.array([[np.trace(V@Y@W@Y).real for W in P] for V in P]); return (T**4).sum()/D**2, T
def efun(rho,P):
    D=rho.shape[0]; return sum(np.trace(rho@V).real**4 for V in P)/D
def gcl(mu):
    D=len(mu); idx=np.arange(D); tot=0
    for a in range(D):
        ma=mu*mu[idx^a]
        for b in range(D): tot+=np.sum(ma*ma[idx^b])**2
    return tot
def Bbound(mu):
    ms=np.sort(mu)[::-1]; s4=np.sum(ms**4); r=len(ms)
    m1=sum(ms[2*i]*ms[2*i+1] for i in range(r//2)); m1l=sum((ms[2*i]*ms[2*i+1])**2 for i in range(r//2))
    return s4**2+(2*m1l+4*m1**2)*(1-s4), s4**2+2*m1l*(1-s4)
ok_a=ok_b=ok_f=True; worst_a=worst_b=-1
for n in [2,3]:
    P=paulis(n); D=2**n
    for trial in range(40):
        r=rng.integers(2,D+1); mu=np.zeros(D); mu[:r]=np.sort(rng.random(r)**rng.choice([0.5,1,3]))[::-1]; mu/=np.linalg.norm(mu)
        U=haar(D) if trial%4 else np.eye(D)
        Y=U@np.diag(mu)@U.conj().T; rho=Y@Y
        G,T=Gfun(Y,P); B,Be=Bbound(mu); e=efun(rho,P)
        ok_a&= e<=Be+1e-9; worst_a=max(worst_a,e-Be)
        ok_b&= G<=B+1e-9; worst_b=max(worst_b,G-B)
        TY=(T/D)**2; lam=np.linalg.eigvalsh((TY+TY.T)/2).max()
        ok_f&= lam<=np.trace(rho@rho).real/D+1e-9
        if trial%4==0:
            assert abs(G-gcl(mu))<1e-9
print('(a) e(rho)<=s^2+2 m1(lam)(1-s):',ok_a,worst_a,' (b) G<=B:',ok_b,worst_b,' (f) lam_max(T_Y)<=TrY^4/D:',ok_f)
# (c) classical profiles monotone in a
def c(k,kp,a): return sum(1 for i in range(k) if (i^a)<kp)
mono=True
for k in range(1,33):
    for kp in range(1,33):
        prof=[c(k,kp,a) for a in range(64)]
        mono&= all(prof[i]>=prof[i+1] for i in range(63))
print('(c) classical profiles c_{kk\'}(a) nonincreasing in a:',mono)
# (d) one-sided Pauli rotation formula
n=4; D=2**n; P=paulis(n)   # bipartite 2+2 qubits
nA=2; DA=4
mu=np.sort(rng.random(DA))[::-1]; mu/=np.linalg.norm(mu)
psi=np.zeros(D,dtype=complex)
for x in range(DA): psi[x*DA+x]=mu[x]
def F(psi): return sum((psi.conj()@(V@psi)).real**4 for V in P)/D
F0=F(psi); okd=True
PA=paulis(nA)[1:]
for Pl in PA:
    Pf=np.kron(Pl,np.eye(DA))
    comm=sum((psi.conj()@(V@psi)).real**4 for V in P if np.allclose(V@Pf,Pf@V))/D
    anti=F0-comm
    for th in [0.1,np.pi/8,0.7,1.3]:
        ps=(np.cos(th)*np.eye(D)-1j*np.sin(th)*Pf)@psi
        okd&= abs(F(ps)-(comm+anti*(3+np.cos(8*th))/4))<1e-10
print('(d) F(e^{-i th P_A} psi_mu)=F_comm+F_anti(3+cos 8th)/4 :',okd)
# generic state: pure sinusoid of frequency 8
psi=rng.normal(size=D)+1j*rng.normal(size=D); psi/=np.linalg.norm(psi)
Pf=np.kron(PA[5],np.eye(DA)); ths=np.linspace(0,np.pi/4,9)[:-1]
vals=np.array([F((np.cos(t)*np.eye(D)-1j*np.sin(t)*Pf)@psi) for t in ths])
ft=np.fft.fft(vals)/len(vals); print('    generic state: Fourier modes of F over one period (only k=0,1,7 nonzero):',np.round(abs(ft),8))
