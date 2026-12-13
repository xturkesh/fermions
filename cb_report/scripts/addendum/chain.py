# Numerical check of the new chain inequalities (all in the frame picture).
import numpy as np, itertools, sys
n=int(sys.argv[1]); r=int(sys.argv[2]); seed=int(sys.argv[3]); ntr=int(sys.argv[4])
D=2**n; rng=np.random.default_rng(seed)
I2=np.eye(2); Xm=np.array([[0,1],[1,0]]); Ym=np.array([[0,-1j],[1j,0]]); Zm=np.diag([1.,-1.])
PA=[]; SG=[]
for idx in itertools.product(range(4),repeat=n):
    M=np.array([[1.0+0j]])
    for k in idx: M=np.kron(M,[I2,Xm,Ym,Zm][k])
    PA.append(M); SG.append((-1)**sum(1 for k in idx if k==2))
PA=np.array(PA); SG=np.array(SG)
m=r//2
def stats(B, mu=None):
    M=np.einsum('xa,vxy,yb->vab',B.conj(),PA,B)          # Hermitian frame
    K=np.einsum('xa,vxy,yb->vab',B.conj(),PA,B.conj())   # bilinear frame K=B^dag V conj(B)
    p1=np.trace(M,axis1=1,axis2=2).real; M2=M@M; p2=np.trace(M2,axis1=1,axis2=2).real
    p3=np.trace(M2@M,axis1=1,axis2=2).real; p4=np.trace(M2@M2,axis1=1,axis2=2).real
    e=np.sum(p1**4)/D; u=np.sum(p4)/D; t=np.sum(p1*p3)/D
    eps4=(e-3*u+2*t)/6
    # Pfaffian formula
    anti=SG==-1
    Ka=K[anti]; q2=np.einsum('vab,vab->v',Ka,Ka.conj()).real; KK=np.einsum('vab,vcb->vac',Ka,Ka.conj()); q4=np.einsum('vac,vca->v',KK,KK).real
    eps4_pf=np.sum(q2**2-2*q4)/(3*D)
    # cube level (flat): Gram matrices
    G=np.einsum('vab,wba->vw',M,M)           # Tr(M_V M_W)
    TrX2=np.sum(np.abs(G)**4)/D**2
    Kv=K.reshape(len(K),-1); GK=Kv.conj()@Kv.T
    sym=~anti
    zsd=np.sum(np.abs(GK[np.ix_(sym,sym)])**4)/D**2; zda=np.sum(np.abs(GK[np.ix_(anti,anti)])**4)/D**2
    # U = int int Tr[(M_V M_W)^4]
    U=0.0; T=0.0
    for v in range(len(M)):
        N=M[v][None,:,:]@M; N2=N@N
        U+=np.sum(np.trace(N2@N2,axis1=1,axis2=2).real); T+=np.sum((np.trace(N,axis1=1,axis2=2)*np.trace(N2@N,axis1=1,axis2=2)).real)
    U/=D**2; T/=D**2
    return dict(e=e,u=u,t=t,eps4=eps4,eps4_pf=eps4_pf,TrX2=TrX2,zsd=zsd,zda=zda,U=U,T=T)
for tr in range(ntr):
    A=rng.normal(size=(D,r))+1j*rng.normal(size=(D,r)); B,_=np.linalg.qr(A)
    if tr==0: B=np.eye(D)[:,:r].astype(complex)     # classical initial segment
    s=stats(B)
    zs_minus_za=s['U']; 
    print('trial',tr,{k:round(float(v),4) for k,v in s.items()})
    print('    checks: eps4 pf-formula diff',abs(s['eps4']-s['eps4_pf'])<1e-8,'| TrX2=zsd+zda',abs(s['TrX2']-s['zsd']-s['zda'])<1e-8,
          '| U<=e',s['U']<=s['e']+1e-9,'| zda<=4m^2 r(r-1)/2',s['zda']<=4*m*m*r*(r-1)/2+1e-9,'| (V)',s['u']<=r*r-abs(r-s['t'])+1e-9,
          '| eps4<=(m-1)r(r-1)/3',s['eps4']<=(m-1)*r*(r-1)/3+1e-9,'| TrX2<= e+4m^2 r(r-1)',s['TrX2']<=s['e']+4*m*m*r*(r-1)+1e-9)
