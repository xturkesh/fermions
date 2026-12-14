# Operator version (FCO-op): for a rank-r projector P on R^D and r' particles,
#   O_g(P) = sum_W Gamma(W)^T g(dGamma(P)) Gamma(W)  on Lambda^{r'} R^D ;  claim  lambda_max <= D * sum_a g(c_{r,r'}(a))
# usage: python3 fcoop.py n r rp t ntrials [seed] [nit]
import numpy as np, sys, itertools
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); r=int(sys.argv[2]); rp=int(sys.argv[3]); targ=sys.argv[4]; t=0.0 if targ=="C2" else float(targ); ntr=int(sys.argv[5])
seed=int(sys.argv[6]) if len(sys.argv)>6 else 0
NIT=int(sys.argv[7]) if len(sys.argv)>7 else 600
D=2**n
subs=list(itertools.combinations(range(D),rp)); idx={J:i for i,J in enumerate(subs)}; M=len(subs)
subsA=np.array(subs)
def perm_sign(lst):
    s=1; l=list(lst)
    for i in range(len(l)):
        for j in range(i+1,len(l)):
            if l[i]>l[j]: s=-s
    return s
# signed permutation of Lambda^{rp}(X^a Z^b):  e_J -> (-1)^{b.SumJ} sgn * e_{J+a}
xs=np.zeros((D,M),dtype=int); sg=np.zeros((D,M))
for a in range(D):
    for i,J in enumerate(subs):
        Ja=[x^a for x in J]; xs[a,i]=idx[tuple(sorted(Ja))]; sg[a,i]=perm_sign(Ja)
sumJ=np.array([np.bitwise_xor.reduce(J) for J in subsA])
par=lambda v: bin(v).count('1')&1
zs=np.array([[(-1)**par(b&sumJ[i]) for i in range(M)] for b in range(D)],dtype=float)
c=np.array([sum(1 for x in range(rp) if (x^a)<r) for a in range(D)])
g=(lambda N: N*(N-1)/2.0) if targ=="C2" else (lambda N: np.maximum(N-t,0.0))
cl=D*g(c).sum()
print('n',n,'r',r,'rp',rp,'t',t,'dim',M,'classical',cl,flush=True)
gj=jnp.array(g(np.arange(rp+1)))
xsj=jnp.array(xs); sgj=jnp.array(sg); zsj=jnp.array(zs)
def twirl(G):
    # sum over b of Z-conj: G_ij * sum_b zs[b,i] zs[b,j] = D * G_ij [sumJ_i==sumJ_j]
    mask=jnp.array((sumJ[:,None]==sumJ[None,:]).astype(float))*D
    Gz=G*mask
    out=jnp.zeros_like(G)
    for a in range(D):
        # (Gamma(X^a)^T Gz Gamma(X^a))_{ij} = sg[a,i] sg[a,j] Gz[xs[a,i], xs[a,j]]
        out=out+(sgj[a][:,None]*sgj[a][None,:])*Gz[xsj[a]][:,xsj[a]]
    return out
subsJ=jnp.array(subsA)
def compound(O):
    # Lambda^{rp}(O): minors O[J,K]
    sub=O[subsJ[:,None,:,None],subsJ[None,:,None,:]]   # M x M x rp x rp
    return jnp.linalg.det(sub)
occ=np.array([sum(1 for x in J if x<r) for J in subs])
gocc=jnp.array(g(occ))
def lam(Mat):
    O,_=jnp.linalg.qr(Mat)
    L=compound(O)                # e'_K = sum_J L[J,K] e_J  (columns = new basis)
    G=(L*gocc[None,:])@L.T
    T=twirl(G)
    return jnp.linalg.eigvalsh(T)[-1]
vg=jax.jit(jax.value_and_grad(lam))
rng=np.random.default_rng(seed); worst=-1
for tr in range(ntr):
    typ=tr%3
    if typ==0: Mat=rng.normal(size=(D,D))
    elif typ==1: Mat=np.eye(D)+0.3*rng.normal(size=(D,D))
    else: Mat=np.eye(D)[:,rng.permutation(D)]+0.5*rng.normal(size=(D,D))
    Mat=jnp.array(Mat); m=jnp.zeros_like(Mat); v=jnp.zeros_like(Mat); lr=0.03; best=-1
    for it in range(NIT):
        val,gr=vg(Mat); best=max(best,float(val))
        m=0.9*m+0.1*gr; v=0.999*v+0.001*gr**2
        Mat=Mat+lr*(m/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
        if it==int(0.7*NIT): lr=0.005
    worst=max(worst,best/cl)
    print(tr,typ,'best',best,'ratio',best/cl,flush=True)
print('WORST ratio',worst)
