# (1) spectrum of sum_{|K|=4, K subset [5]} T_K on Lambda^5(R^D) is contained in {1,-5}
# (2) <S| sum_K T_K |S> = f_2(S) for real and complex Slater determinants (f_2 = sum_H sum_{pi,pi'||H} det P[pi,pi'])
import numpy as np, itertools
def planes_by_dir(n):
    D=2**n; dirs={}
    for a in range(1,D):
        for b in range(a+1,D):
            H=tuple(sorted({0,a,b,a^b}))
            dirs.setdefault(H,None)
    out={}
    for H in dirs:
        cos=set()
        for x in range(D): cos.add(tuple(sorted(x^h for h in H)))
        out[H]=sorted(cos)
    return out
def f2(P,n):
    tot=0
    for H,cos in planes_by_dir(n).items():
        for p in cos:
            for q in cos:
                tot+=np.linalg.det(P[np.ix_(p,q)])
    return tot
def perm_sign(seq):
    seq=list(seq); s=1
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
    return s
def That(n,N):
    # matrix of sum_{|K|=4} T_K on Lambda^N(R^D) in the basis e_J (J sorted N-subsets)
    D=2**n; subs=list(itertools.combinations(range(D),N)); idx={J:i for i,J in enumerate(subs)}
    M=np.zeros((len(subs),len(subs)))
    for J in subs:
        for K in itertools.combinations(range(N),4):
            sig=0
            for k in K: sig^=J[k]
            new=list(J)
            for k in K: new[k]=J[k]^sig
            if len(set(new))<N: continue
            s=perm_sign(new); M[idx[tuple(sorted(new))],idx[J]]+=s
    return M,subs
n=3; D=8
M5,subs5=That(n,5)
ev=np.linalg.eigvalsh((M5+M5.T)/2); print('symmetric:',np.allclose(M5,M5.T),' distinct eigenvalues on Lambda^5 R^8:',sorted(set(np.round(ev,8))))
rng=np.random.default_rng(1)
for N in (5,6):
    M,subs=That(n,N)
    print('N',N,'top eigenvalue of sum_K T_K on Lambda^N R^8:',round(np.linalg.eigvalsh((M+M.T)/2)[-1],8))
    for kind in ('real','cplx'):
        A=rng.normal(size=(D,N))+(1j*rng.normal(size=(D,N)) if kind=='cplx' else 0)
        F,_=np.linalg.qr(A); P=F@F.conj().T
        S=np.array([np.linalg.det(F[list(J),:]) for J in subs])
        val=np.vdot(S,M@S)
        print('   ',kind,'<S|That|S> =',np.round(val,10),'  f2(P) =',np.round(f2(P,n),10))
