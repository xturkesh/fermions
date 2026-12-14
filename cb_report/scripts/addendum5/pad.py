import numpy as np, itertools, sys, time
P1=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
def paulis(n):
    out=[]
    for idx in itertools.product(range(4),repeat=n):
        M=np.array([[1.0+0j]])
        for i in idx: M=np.kron(M,P1[i])
        out.append(M)
    return np.array(out)
n=4; D=2**n; W=paulis(n)
def GG(V,lam):
    A=np.einsum('ai,kab,bj->kij',V.conj(),W,V)
    C=lam[None,:,None]*A
    x=np.einsum('kij,lji->kl',C,C).real
    G=(x**4).sum()/D**2
    B=np.einsum('kl,lij->kij',x**3,A)
    E=lam[None,:,None]*B*lam[None,None,:]
    g=(16.0/D**2)*np.einsum('kab,bi,kij->aj',W,V,E)
    return G,g
def qf(Z):
    Q,R=np.linalg.qr(Z); return Q*(np.diag(R)/np.abs(np.diag(R)))[None,:]
def ascend(V,lam,iters):
    G,g=GG(V,lam); eta=0.5
    for it in range(iters):
        xi=g-V@((V.conj().T@g+g.conj().T@V)/2)
        nx=np.linalg.norm(xi)
        if nx<1e-10: break
        ok=False
        for bt in range(12):
            V2=qf(V+eta*xi/max(nx,1e-12)*min(1.0,nx*10))
            G2,g2=GG(V2,lam)
            if G2>G: V,G,g=V2,G2,g2; eta*=1.3; ok=True; break
            eta*=0.5
        if not ok: break
    return V,G
def classical(lam):
    r=len(lam); V=np.zeros((D,r),dtype=complex); V[:r,:r]=np.eye(r)
    return GG(V,lam)[0]
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
t0=time.time()
cases=[('flat r=3',np.ones(3),6),('flat r=5',np.ones(5),4),('flat r=6',np.ones(6),3),('flat r=7',np.ones(7),3)]
for k in range(3):
    cases.append(('rank-3 spectrum %d'%k,np.sort(rng.random(3))[::-1]+0.05,3))
for name,lam,starts in cases:
    r=len(lam); gcl=classical(lam); best=-1
    for s in range(starts):
        if time.time()-t0>85: break
        if s%2==0: Z=rng.normal(size=(D,r))+1j*rng.normal(size=(D,r))
        else:
            Z=np.zeros((D,r),dtype=complex); Z[:r,:r]=np.eye(r); Z=Z+0.3*(rng.normal(size=(D,r))+1j*rng.normal(size=(D,r)))
        V,G=ascend(qf(Z),lam,250)
        best=max(best,G)
    print("%-18s classical=%.6f  best found=%.6f  ratio=%.6f %s"%(name,gcl,best,best/gcl,"  <-- EXCEEDS" if best>gcl*(1+1e-9) else ""))
print("time %.1fs"%(time.time()-t0))
