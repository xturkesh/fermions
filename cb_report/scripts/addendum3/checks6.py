# Part 5: (i) real identity f2(P)=Tr(F4 Lambda^4 P); (ii) block-diagonal theorem (non-commuting blocks) n=2;
# (iii) doubling inequality Phi_n(P) <= sum_c Phi_n(X^[c]) for n=2; (iv) classical value of the doubled bound for rank 3
import numpy as np, itertools
rng=np.random.default_rng(5)
# ---------- (i) ----------
n=3; D=8
quad=list(itertools.combinations(range(D),4)); qi={q:i for i,q in enumerate(quad)}
def compound4(P):
    M=np.zeros((len(quad),len(quad)))
    for i,a in enumerate(quad):
        for j,b in enumerate(quad):
            M[i,j]=np.linalg.det(P[np.ix_(a,b)])
    return M
def perm_sign(seq):
    s=1; seq=list(seq)
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
    return s
F4=np.zeros((len(quad),len(quad)))
for i,a in enumerate(quad):
    s=a[0]^a[1]^a[2]^a[3]; b=[x^s for x in a]
    F4[qi[tuple(sorted(b))],i]=perm_sign(b)
def realpaulis(n):
    D=2**n; out=[]
    for a in range(D):
        for b in range(D):
            W=np.zeros((D,D))
            for x in range(D): W[x^a,x]=(-1)**bin(b&x).count('1')
            out.append((a,b,W))
    return out
RP=realpaulis(n)
anti=[W for a,b,W in RP if bin(a&b).count('1')%2==1]
ok=True
for r in (4,5,6):
    A=rng.normal(size=(D,r)); Qm,_=np.linalg.qr(A); P=Qm@Qm.T
    L=compound4(P)
    t1=np.trace(F4@L)
    t2=sum(np.trace(compound4(V)@L) for V in anti)*2/D
    fQ=0.25*t1+0.25*t2
    print('real r=%d: Tr(F4 L4P)=%.10f  (2/D)sum_a Tr(L4V L4P)=%.10f (=3x? %.10f)  Tr(Q L4P)=%.10f'%(r,t1,t2,t2/3,fQ))
    ok&=abs(t2-3*t1)<1e-8
    # complex subspace: identity should fail in general
A=rng.normal(size=(D,5))+1j*rng.normal(size=(D,5)); Qm,_=np.linalg.qr(A); P=Qm@Qm.conj().T
def compound4c(P):
    M=np.zeros((len(quad),len(quad)),dtype=complex)
    for i,a in enumerate(quad):
        for j,b in enumerate(quad):
            M[i,j]=np.linalg.det(P[np.ix_(a,b)])
    return M
L=compound4c(P); t1=np.trace(F4@L).real; t2=sum(np.trace(compound4(V)@L) for V in anti).real*2/D
print('complex r=5: Tr(F4 L4P)=%.6f  (2/D)sum=%.6f  ratio %.4f (no identity expected)'%(t1,t2,t2/t1))
# ---------- cube machinery n=2 ----------
n=2; D=4
eps=list(itertools.product((0,1),repeat=3))
C=np.zeros((D,)*8)
for s,a,b,c in itertools.product(range(D),repeat=4):
    C[tuple(s^(e[0]*a)^(e[1]*b)^(e[2]*c) for e in eps)]+=1
C/=D**2
def Phi(Xs):
    T=C.astype(complex)
    for t in range(8):
        T=np.moveaxis(np.tensordot(Xs[t],T,axes=([1],[t])),0,t)
    return (D**4*np.vdot(C,T)).real
def Ncl(rs):
    cnt=0
    for s,a,b,c in itertools.product(range(D),repeat=4):
        if all((s^(e[0]*a)^(e[1]*b)^(e[2]*c))<rs[t] for t,e in enumerate(eps)): cnt+=1
    return cnt
RM=[tuple((a0+a1*e[0]+a2*e[1]+a3*e[2])%2 for e in eps) for a0,a1,a2,a3 in itertools.product((0,1),repeat=4)]
def haar(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Q,R=np.linalg.qr(A); return Q*(np.diag(R)/abs(np.diag(R)))
def randproj(d,r):
    U=haar(d); return U[:,:r]@U[:,:r].conj().T
# ---------- (ii) block-diagonal, non-commuting blocks ----------
worst=-1e9
for trial in range(300):
    Ps=[];rs=[]
    for t in range(8):
        w=haar(2); r0=rng.integers(0,3); r1=rng.integers(0,3)
        P=np.kron(np.outer(w[:,0],w[:,0].conj()),randproj(2,r0))+np.kron(np.outer(w[:,1],w[:,1].conj()),randproj(2,r1))
        Ps.append(P); rs.append(r0+r1)
    if min(rs)==0: continue
    worst=max(worst,Phi(Ps)-Ncl(rs))
print('(ii) block-diagonal (control qubit, non-commuting targets) n=2: worst Phi-N =',worst); ok&=worst<1e-9
# ---------- (iii) doubling inequality ----------
def psd_sqrt(M):
    w,v=np.linalg.eigh((M+M.conj().T)/2); w=np.clip(w,0,None); return (v*np.sqrt(w))@v.conj().T
worst=-1e9; ratio=[]
for trial in range(200):
    Ps=[]; X0=[]; X1=[]
    for t in range(8):
        r=rng.integers(1,4); P=randproj(4,r); Ps.append(P)
        A=P[:2,:2]; B=P[2:,2:]; Cb=P[:2,2:]
        absCd=psd_sqrt(Cb@Cb.conj().T); absC=psd_sqrt(Cb.conj().T@Cb)
        Z=np.zeros((2,2))
        X0.append(np.block([[A,Z],[Z,absCd]])); X1.append(np.block([[absC,Z],[Z,B]]))
    lhs=Phi(Ps); rhs=sum(Phi([X1[t] if c[t] else X0[t] for t in range(8)]) for c in RM)
    worst=max(worst,lhs-rhs); ratio.append(lhs/rhs)
print('(iii) doubling inequality n=2: worst Phi(P)-sum_c Phi(X^[c]) =',worst,' max ratio',max(ratio)); ok&=worst<1e-9
# ---------- (iv) classical value of the doubled bound, rank 3 at D=4 ----------
def Phicl(fs,m):
    Dm=2**m; tot=0.0
    for s,a,b,c in itertools.product(range(Dm),repeat=4):
        p=1.0
        for t,e in enumerate(eps):
            p*=fs[t][s^(e[0]*a)^(e[1]*b)^(e[2]*c)]
            if p==0: break
        tot+=p
    return tot
for u in (1.0,0.9,0.8,0.7,0.6,0.5):
    c2=u; s2=1-u; cs=np.sqrt(c2*s2)
    f=np.array(sorted([1,1,c2,s2,cs,cs,0,0],reverse=True))
    print('(iv) u=%.1f  Phi^cl_3(f*)=%.4f   (N_2(3)=45)'%(u,Phicl([f]*8,3)))
print('PART5 ALL OK' if ok else 'PART5 FAILURE')
