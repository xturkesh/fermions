# sanity check of the inductive formula for the quartet lemma (critical case k1=0, g=4)
import numpy as np, itertools
rng=np.random.default_rng(0)
def frameD(B,N):
    # B: (4N) x r isometry, sites y=0..N-1 with 4 modes each. D(P)=sum_{y,y'} det P_{yy'}
    P=B@B.conj().T
    tot=0
    for y in range(N):
        for yp in range(N):
            tot+=np.linalg.det(P[4*y:4*y+4,4*yp:4*yp+4])
    return tot.real
def omega(vecs,N,sites):
    # Omega(v1..v4)=sum_{y in sites} det [v_j(y,sigma)]
    V=np.array(vecs).T  # (4N) x 4
    return sum(np.linalg.det(V[4*y:4*y+4,:]) for y in sites)
def restnorm(Bsub,N):
    # ||Omega_rest restricted to span(Bsub)||^2 = sum over 4-subsets of columns |Omega_rest|^2 (Bsub orthonormal columns)
    k=Bsub.shape[1]; tot=0
    for I in itertools.combinations(range(k),4):
        tot+=abs(omega([Bsub[:,i] for i in I],N,range(1,N)))**2
    return tot
maxerr=0
for trial in range(40):
    N=rng.integers(2,5); d0=rng.integers(0,6)
    dim_rest=4*(N-1)
    if d0+4>dim_rest: continue
    M=rng.normal(size=(dim_rest,d0+4))+1j*rng.normal(size=(dim_rest,d0+4))
    Qm,_=np.linalg.qr(M)
    f=Qm[:,:4]; T0=Qm[:,4:]
    th=rng.uniform(0,np.pi/2,4); c=np.cos(th); s=np.sin(th)
    B=np.zeros((4*N,d0+4),dtype=complex)
    for k in range(4):
        B[k,k]=c[k]; B[4:,k]=s[k]*f[:,k]
    B[4:,4:]=T0
    lhs=frameD(B,N)
    # y_L via Y_K = ||Omega_rest|_{f_K + T0}||^2 and Moebius inversion
    Y={}
    for r_ in range(5):
        for K in itertools.combinations(range(4),r_):
            sub=np.zeros((4*N,len(K)+d0),dtype=complex)
            for i,k in enumerate(K): sub[4:,i]=f[:,k]
            sub[4:,len(K):]=T0
            Y[K]=restnorm(sub,N)
    y={}
    for r_ in range(5):
        for K in itertools.combinations(range(4),r_):
            y[K]=sum((-1)**(len(K)-len(L))*Y[L] for l in range(len(K)+1) for L in itertools.combinations(K,l))
    C=np.prod(c); S=np.prod(s)
    diag=C**2+sum(np.prod(s[list(L)])**2*y[L] for L in y)
    fz=np.zeros((4*N,4),dtype=complex); fz[4:,:]=f
    om=omega([fz[:,k] for k in range(4)],N,range(1,N))
    cross=2*C*S*om.real   # Omega_1(e1..e4)=1
    err=min(abs(lhs-diag-cross),abs(lhs-diag+cross))
    maxerr=max(maxerr,err)
    assert min(y.values())>-1e-9
    assert abs(y[(0,1,2,3)]-abs(om)**2)<1e-9
    assert lhs<= (d0+4)//4+1e-9
print('max formula error',maxerr)
