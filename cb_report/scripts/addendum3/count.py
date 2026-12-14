# (Count): for odd r and a rank-rq projector Q on R^D:  || Tr_com( Lambda^r Q ) ||_inf <= A_0(r,rq) = #{a: [0,r)+a subset [0,rq)}
# usage: python3 count.py n r rq ntrials [nit] [seed]
import numpy as np, sys, itertools
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
n=int(sys.argv[1]); r=int(sys.argv[2]); rq=int(sys.argv[3]); ntr=int(sys.argv[4])
NIT=int(sys.argv[5]) if len(sys.argv)>5 else 600
seed=int(sys.argv[6]) if len(sys.argv)>6 else 0
D=2**n
subs=list(itertools.combinations(range(D),r)); idx={J:i for i,J in enumerate(subs)}
def perm_sign(l):
    s=1
    for i in range(len(l)):
        for j in range(i+1,len(l)):
            if l[i]>l[j]: s=-s
    return s
xr=lambda J: int(np.bitwise_xor.reduce(np.array(J)))
J0s=[J for J in subs if xr(J)==0]; m=len(J0s)
ix=np.zeros((D,m),dtype=int); sg=np.zeros((D,m))
for a in range(D):
    for i,J in enumerate(J0s):
        Ja=[x^a for x in J]; ix[a,i]=idx[tuple(sorted(Ja))]; sg[a,i]=perm_sign(Ja)
A0=sum(1 for a in range(D) if all((x^a)<rq for x in range(r)))
print('n',n,'r',r,'rq',rq,'dim M',m,'A0',A0,flush=True)
subsJ=jnp.array(np.array(subs)); colsJ=jnp.array(np.array(list(itertools.combinations(range(rq),r))))
ixj=jnp.array(ix); sgj=jnp.array(sg)
def lam(Mat):
    V,_=jnp.linalg.qr(Mat)                      # D x rq
    sub=V[subsJ[:,None,:,None],colsJ[None,:,None,:]]   # C(D,r) x C(rq,r) x r x r
    L=jnp.linalg.det(sub)                       # compound
    T=jnp.zeros((m,m))
    for a in range(D):
        La=sgj[a][:,None]*L[ixj[a]]
        T=T+La@La.T
    return jnp.linalg.eigvalsh(T)[-1]
vg=jax.jit(jax.value_and_grad(lam))
rng=np.random.default_rng(seed); worst=-1
for tr in range(ntr):
    typ=tr%3
    if typ==0: Mat=rng.normal(size=(D,rq))
    elif typ==1: Mat=np.eye(D)[:,:rq]+0.3*rng.normal(size=(D,rq))
    else: Mat=np.eye(D)[:,rng.permutation(D)[:rq]]+0.6*rng.normal(size=(D,rq))
    Mat=jnp.array(Mat); mm=jnp.zeros_like(Mat); v=jnp.zeros_like(Mat); lr=0.03; best=-1
    for it in range(NIT):
        val,gr=vg(Mat); best=max(best,float(val))
        mm=0.9*mm+0.1*gr; v=0.999*v+0.001*gr**2
        Mat=Mat+lr*(mm/(1-0.9**(it+1)))/(jnp.sqrt(v/(1-0.999**(it+1)))+1e-9)
        if it==int(0.7*NIT): lr=0.004
    worst=max(worst,best/A0)
    print(tr,typ,'best',best,'ratio',best/A0,flush=True)
print('WORST ratio',worst)
