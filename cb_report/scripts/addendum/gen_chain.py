# General-spectrum checks of the cube-level decomposition (all in exact double precision, random instances):
#   G = G_s + G_a ,  U := G_s - G_a = (1/D^2) sum_{V,W} Tr[(V Y W Y)^4]  <=  e(rho) := (1/D) sum_V Tr(rho V)^4 , rho=Y^2
#   G = 3U - 2U3 + 6 G_alt ,  G_a <= 4 m1^2 e2(mu^2) ,  m1 = sum_i mu_{2i} mu_{2i+1}
#   O-positivity: (1/D) sum_V Tr(P0 V)^3 Tr(P1 V) >= 0 for PSD P0,P1
import numpy as np, itertools, sys
n=int(sys.argv[1]); r=int(sys.argv[2]); seed=int(sys.argv[3]); ntr=int(sys.argv[4])
D=2**n; rng=np.random.default_rng(seed)
I2=np.eye(2); Xm=np.array([[0,1],[1,0]]); Ym=np.array([[0,-1j],[1j,0]]); Zm=np.diag([1.,-1.])
PA=[]; SG=[]
for idx in itertools.product(range(4),repeat=n):
    M=np.array([[1.0+0j]])
    for k in idx: M=np.kron(M,[I2,Xm,Ym,Zm][k])
    PA.append(M); SG.append((-1)**sum(1 for k in idx if k==2))
PA=np.array(PA); SG=np.array(SG); anti=SG==-1; sym=~anti
def e4(N):
    p1=np.trace(N,axis1=-2,axis2=-1); N2=N@N; p2=np.trace(N2,axis1=-2,axis2=-1); p3=np.trace(N2@N,axis1=-2,axis2=-1); p4=np.trace(N2@N2,axis1=-2,axis2=-1)
    return (p1**4-6*p1**2*p2+3*p2**2+8*p1*p3-6*p4)/24, p1,p2,p3,p4
def run(B,mu):
    Y=(B*mu)@B.conj().T; rho=Y@Y
    # Gamma[V,W]=Tr(V Y W Y^T)
    A1=np.einsum('vab,bc->vac',PA,Y); A2=np.einsum('wab,bc->wac',PA,Y.T)
    Gam=np.einsum('vab,wba->vw',A1,A2)
    G=np.sum(np.abs(Gam)**4)/D**2
    Gs=np.sum(np.abs(Gam[np.ix_(sym,sym)])**4)/D**2; Ga=np.sum(np.abs(Gam[np.ix_(anti,anti)])**4)/D**2
    cross=np.abs(Gam[np.ix_(sym,anti)]).max()
    # direct G, U, U3, G_alt from N=V Y W Y
    A3=np.einsum('wab,bc->wac',PA,Y)
    Gd=0;U=0;U3=0;Galt=0
    for v in range(len(PA)):
        N=A1[v][None]@A3
        ee,p1,p2,p3,p4=e4(N)
        Gd+=np.sum(p1**4).real; U+=np.sum(p4).real; U3+=np.sum(p1*p3).real; Galt+=np.sum(ee).real
    Gd/=D**2;U/=D**2;U3/=D**2;Galt/=D**2
    erho=np.sum(np.einsum('vab,ba->v',PA,rho).real**4)/D
    ms=np.sort(mu)[::-1]; m1=sum(ms[2*i]*ms[2*i+1] for i in range(len(ms)//2)); e2=(np.sum(mu**2)**2-np.sum(mu**4))/2
    return dict(G=G,Gd=Gd,Gs=Gs,Ga=Ga,U=U,U3=U3,Galt=Galt,erho=erho,bndGa=4*m1**2*e2,cross=cross)
for tr in range(ntr):
    mu=np.sort(rng.random(r))[::-1]; mu/=np.linalg.norm(mu)
    if tr==0: B=np.eye(D)[:,:r].astype(complex)
    else:
        A=rng.normal(size=(D,r))+1j*rng.normal(size=(D,r)); B,_=np.linalg.qr(A)
    s=run(B,mu)
    print('trial',tr,{k:round(float(v),6) for k,v in s.items()})
    print('   G=Gd',abs(s['G']-s['Gd'])<1e-9,'| G=Gs+Ga',abs(s['G']-s['Gs']-s['Ga'])<1e-9,'| U=Gs-Ga',abs(s['U']-s['Gs']+s['Ga'])<1e-9,
          '| U<=e(rho)',s['U']<=s['erho']+1e-10,' (U-e=%.3e)'%(s['U']-s['erho']),'| G=3U-2U3+6Galt',abs(s['G']-3*s['U']+2*s['U3']-6*s['Galt'])<1e-9,
          '| Ga<=bnd',s['Ga']<=s['bndGa']+1e-10)
# O-positivity
for tr in range(3):
    A=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)); Q,_=np.linalg.qr(A); P0=Q[:,:3]@Q[:,:3].conj().T; P1=Q[:,3:5]@Q[:,3:5].conj().T
    p0=np.einsum('vab,ba->v',PA,P0).real; p1=np.einsum('vab,ba->v',PA,P1).real
    print('O-pos: int p0^3 p1 =',np.sum(p0**3*p1)/D,' int p0 p1^3 =',np.sum(p0*p1**3)/D)
