# Part 3: new reformulations. (N1) Gowers-U3 form of F; (N2) cube (Hamming) state form of the 8-linear form;
# (N3) XOR-transform (information-set) form; classical count.
import numpy as np, itertools
rng=np.random.default_rng(5)
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1.,-1.]); Yp=1j*X@Z
def paulis(n,real=False):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.+0j]])
        for i in idx: M=np.kron(M,[I2,X,(X@Z if real else Yp),Z][i])
        out.append(M)
    return np.array(out)
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
ok=True
# (N1)
for N in (2,3,4):
    Dt=2**N; Ps=paulis(N)
    for t in range(5):
        psi=rng.normal(size=Dt)+1j*rng.normal(size=Dt); psi/=np.linalg.norm(psi)
        F=np.sum(np.einsum('i,pij,j->p',psi.conj(),Ps,psi).real**4)/Dt
        G=0.0
        for a in range(Dt):
            for b in range(Dt):
                s=np.arange(Dt); G+=abs(np.sum(psi[s]*psi[s^a]*psi[s^b]*psi[s^a^b]))**2
        ok&=abs(F-G)<1e-10
print('(N1) F = sum_{a,b}|sum_s psi(s)psi(s+a)psi(s+b)psi(s+a+b)|^2 :',ok)
# (N2),(N3)
eps=list(itertools.product((0,1),repeat=3))      # vertex order (e1,e2,e3); index = 4e1+2e2+e3
for n in (1,2):
    D=2**n; Pr=paulis(n,real=True)
    for trial in range(3):
        ranks=rng.integers(1,D+1,size=8)
        P=[]
        for r in ranks:
            U=haar(D); P.append(U[:,:r]@U[:,:r].conj().T)
        # cube state as tensor with 8 indices
        C=np.zeros((D,)*8)
        for s in range(D):
            for a in range(D):
                for b in range(D):
                    for c in range(D):
                        idx=tuple(s^(e[0]*a)^(e[1]*b)^(e[2]*c) for e in eps); C[idx]+=1
        C/=D**2
        v=C.astype(complex)
        for t in range(8):
            v=np.moveaxis(np.tensordot(P[t],v,axes=([1],[t])),0,t)
        val_cube=D**4*np.vdot(C,v).real
        # Bell form: edges along first coordinate: pairs (0,e'),(1,e'): vertices t and t+4
        T=np.ones((len(Pr),len(Pr)),dtype=complex)
        for t in range(4):
            T*=np.einsum('vij,jk,wlk,il->vw',Pr,P[t],Pr,P[t+4])    # Tr(V P_0 W^T P_1^T)
        val_bell=np.sum(T).real/D**2
        # information set form: I={000,100,010,001} -> indices 0,4,2,1 ; complement 110,101,011,111 -> 6,5,3,7
        A=P[0]
        for t in (4,2,1): A=np.kron(A,P[t])
        B=P[6]
        for t in (5,3,7): B=np.kron(B,P[t])
        Lm=np.zeros((D**4,D**4))
        for x in itertools.product(range(D),repeat=4):
            y=(x[0]^x[1]^x[2], x[0]^x[1]^x[3], x[0]^x[2]^x[3], x[1]^x[2]^x[3])
            Lm[((y[0]*D+y[1])*D+y[2])*D+y[3], ((x[0]*D+x[1])*D+x[2])*D+x[3]]=1
        val_info=np.trace(A.T@Lm.T@B@Lm).real
        # classical count with the same ranks
        cnt=0
        for s in range(D):
            for a in range(D):
                for b in range(D):
                    for c in range(D):
                        cnt+=all((s^(e[0]*a)^(e[1]*b)^(e[2]*c))<ranks[i] for i,e in enumerate(eps))
        print('n',n,'ranks',ranks,'cube-state form',round(val_cube,8),'Bell form',round(val_bell,8),'info-set form',round(val_info,8),'classical count',cnt)
        ok&=abs(val_cube-val_bell)<1e-7 and abs(val_cube-val_info)<1e-7 and val_cube<=cnt+1e-7
print('PART3 ALL OK' if ok else 'PART3 FAILURE')
