# (R_d): norm of R_E = R(Lambda^3 P_E) (XOR-channel output, trace C(d,3)) vs classical max_w N_3(w);
# refined for d=4: block Y = P^perp R_T P^perp <= 1-q(T).
# usage: python3 r4.py n d seed nstarts mode   (mode 0: maximize lam_max(R_E); mode 1 (d=4): maximize lam_max(Y)+q)
import sys, itertools, numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.optimize import minimize
n=int(sys.argv[1]); d=int(sys.argv[2]); seed=int(sys.argv[3]); nst=int(sys.argv[4]); mode=int(sys.argv[5])
D=2**n
trip=[c for c in itertools.combinations(range(D),3)]
tidx={c:i for i,c in enumerate(trip)}
# group triples by w = x^y^z ; R[w,w'] = sum_H <e_{tau_H(w)}|L3P|e_{tau_H(w')}> , tau_H(w)={w^h}
Hs=sorted({tuple(sorted([a,b,a^b])) for a in range(1,D) for b in range(a+1,D)})
T1=np.zeros((len(Hs),D),dtype=int); sg=np.zeros((len(Hs),D))
def sgn(seq):
    s=1; seq=list(seq)
    for i in range(len(seq)):
        for j in range(i+1,len(seq)):
            if seq[i]>seq[j]: s=-s
    return s
for hi,H in enumerate(Hs):
    for w in range(D):
        t=(w^H[0],w^H[1],w^H[2])
        T1[hi,w]=tidx[tuple(sorted(t))]; sg[hi,w]=sgn(t)
tri=np.array(trip)
T1j=jnp.array(T1); sgj=jnp.array(sg)
def RE(Q):   # Q: D x d isometry
    # Plucker 3-minors: for each triple (rows) and each 3-subset of columns
    cols=jnp.array(list(itertools.combinations(range(d),3)))
    M=Q[tri][:,:,cols]            # ntrip x 3 x ncol x 3
    M=jnp.transpose(M,(0,2,1,3))
    p=jnp.linalg.det(M)           # ntrip x ncol   : <e_trip | basis 3-vector of Lambda^3 E>
    A=p[T1j]*sgj[:,:,None]        # H x w x ncol
    return jnp.einsum('hwc,hvc->wv',A,jnp.conj(A))
planes=sorted({tuple(sorted([x,x^a,x^b,x^a^b])) for x in range(D) for a in range(1,D) for b in range(a+1,D)})
plH={}
for pl in planes:
    H=tuple(sorted([pl[0]^pl[1],pl[0]^pl[2],pl[0]^pl[3]])); plH.setdefault(H,[]).append(pl)
plarr=np.array([pl for H in Hs for pl in plH[H]]); plh=np.repeat(np.arange(len(Hs)),D//4)
def qfun(Q):
    dets=jnp.linalg.det(Q[plarr])   # d must be 4
    Om=jnp.zeros(len(Hs),dtype=dets.dtype).at[plh].add(dets)
    return jnp.sum(jnp.abs(Om)**2)
def obj(params):
    Q,_=jnp.linalg.qr(params[:D*d].reshape(D,d)+1j*params[D*d:].reshape(D,d))
    R=RE(Q)
    if mode==0:
        w=jnp.linalg.eigvalsh(R); return -jnp.sum(w**12)**(1/12.)
    Pb=jnp.conj(Q)@Q.T
    Pp=jnp.eye(D)-Pb
    Y=Pp@R@Pp
    w=jnp.linalg.eigvalsh(Y); return -(jnp.sum(jnp.abs(w)**12)**(1/12.)+qfun(Q))
def exact(params):
    Q,_=jnp.linalg.qr(params[:D*d].reshape(D,d)+1j*params[D*d:].reshape(D,d))
    R=RE(Q)
    if mode==0: return float(jnp.linalg.eigvalsh(R)[-1])
    Pb=jnp.conj(Q)@Q.T; Pp=jnp.eye(D)-Pb
    return float(jnp.linalg.eigvalsh(Pp@R@Pp)[-1]+qfun(Q))
N3=np.zeros(D,dtype=int)
for c in itertools.combinations(range(d),3): N3[c[0]^c[1]^c[2]]+=1
print('classical max N3',N3.max(),flush=True)
rng=np.random.default_rng(seed); best=-1
f=jax.jit(obj)
for s in range(nst):
    x0=rng.normal(size=2*D*d)
    r=minimize(f,jnp.array(x0),method='BFGS',options={'maxiter':500})
    v=exact(r.x); best=max(best,v); print('start',s,'val',round(v,8),flush=True)
print('BEST',best)
