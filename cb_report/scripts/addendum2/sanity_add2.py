# Controlli numerici per l'addendum 2 (livello piano, funzionale f_2, identita' particella-buca, bound N=4).
# uso: python3 sanity_add2.py [n] [seed]
import sys, itertools, numpy as np
n=int(sys.argv[1]) if len(sys.argv)>1 else 3
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
D=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1])
def kron(ops):
    M=np.array([[1.0+0j]])
    for o in ops: M=np.kron(M,o)
    return M
paulis=[kron(p) for p in itertools.product([I2,X,Y,Z],repeat=n)]
anti=[V for V in paulis if np.allclose(V.T,-V)]
assert len(anti)==D*(D-1)//2
Hs=sorted({tuple(sorted([0,a,b,a^b])) for a in range(1,D) for b in range(a+1,D)})
planes={H:sorted({tuple(sorted(x^h for h in H)) for x in range(D)}) for H in Hs}
def Pi_set(A):
    A=set(A); return sum(1 for H in Hs for p in planes[H] if set(p)<=A)
def f2(rho):
    tot=0
    for H in Hs:
        for p in planes[H]:
            for q in planes[H]:
                tot+=np.linalg.det(rho[np.ix_(p,q)])
    return tot.real
def e2(x): x=np.asarray(x); return (x.sum()**2-(x**2).sum())/2
def rand_iso(r):
    M=rng.normal(size=(D,r))+1j*rng.normal(size=(D,r)); Q,_=np.linalg.qr(M); return Q
worst={}
def upd(k,v): worst[k]=max(worst.get(k,-1e9),v)
for trial in range(12):
    r=int(rng.integers(2,D)); B=rand_iso(r)
    lam=np.sort(rng.uniform(0.1,1,r))[::-1] if trial%2 else np.ones(r)
    rho=(B*lam)@B.conj().T
    e=sum(np.trace(rho@V).real**4 for V in paulis)/D
    u=sum(np.trace(np.linalg.matrix_power(V@rho,4)).real for V in paulis)/D
    t=sum((np.trace(np.linalg.matrix_power(V@rho,3))*np.trace(V@rho)).real for V in paulis)/D
    F=f2(rho)
    upd('|e-(3u-2t+24 f2)|',abs(e-(3*u-2*t+24*F)))
    upd('u-(Tr rho^2)^2',u-np.trace(rho@rho).real**2)
    upd('(u-t)-2e2(lam^2)',(u-t)-2*e2(lam**2))
    # formula pfaffiana
    sq=np.sqrt(lam); tot=0
    for V in anti:
        A=(sq[:,None]*(B.conj().T@V@B.conj()))*sq[None,:]
        s=np.linalg.svd(A,compute_uv=False); s2=np.sort(s**2)[::-1][::2]
        tot+=e2(s2)
    upd('|f2-pfaff|',abs(F-2*tot/(3*D)))
    if trial%2==0:
        P=rho
        upd('|ph identity|',abs((F-f2(np.eye(D)-P))-(Pi_set(range(r))-Pi_set(range(D-r)))))
        upd('4 f2 - C(r,3)',4*F-r*(r-1)*(r-2)/6)
        upd('f2 - Kramers',F-(r//2-1)*r*(r-1)/12)
    # diagonale: uguaglianza
    d=np.diag(lam.tolist()+[0]*(D-r)).astype(complex)
    ed=sum(np.trace(d@V).real**4 for V in paulis)/D
    upd('|e_diag-formula|',abs(ed-((lam**2).sum()**2+4*e2(lam**2)+24*f2(d))))
# bound N=4: per psi in Lambda^4 E, sum_H |Omega_H(psi)|^2 <= d/4
I4=list(itertools.combinations(range(D),4)); idx={I:i for i,I in enumerate(I4)}
for trial in range(6):
    d=int(rng.integers(4,D+1)); B=rand_iso(d)
    J4=list(itertools.combinations(range(d),4))
    coef=rng.normal(size=len(J4))+1j*rng.normal(size=len(J4)); coef/=np.linalg.norm(coef)
    val=0
    for H in Hs:
        amp=0
        for p in planes[H]:
            amp+=sum(c*np.linalg.det(B[np.ix_(p,J)]) for c,J in zip(coef,J4))
        val+=abs(amp)**2
    upd('N=4: <Q> - d/4',val-d/4)
for k,v in worst.items(): print(f'{k:28s} max = {v:+.3e}')
print('OK (tutte le quantita'+"'"+' devono essere <= ~1e-9)')
