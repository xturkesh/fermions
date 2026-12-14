# Classical check of the 8-linear nested form at n qubits: common permutation sigma of the basis.
# Phi_sigma(r1..r8) = #{(x,a,b,c): x in S1, x+b in S2, x+c in S3, x+b+c in S4, x+a in S5, x+a+b in S6, x+a+c in S7, x+a+b+c in S8}, S_k = sigma([0,r_k))
import sys, itertools, numpy as np
n=int(sys.argv[1]); ntr=int(sys.argv[2]); nperm=int(sys.argv[3]); indep=(len(sys.argv)>4 and sys.argv[4]=='indep'); rng=np.random.default_rng(0); D=2**n
idx=np.arange(D)
def phi(ind):   # ind: 8 x D 0/1 (or real) arrays
    tot=0.0
    for b in range(D):
        for c in range(D):
            f=ind[0]*ind[1][idx^b]*ind[2][idx^c]*ind[3][idx^b^c]
            g=ind[4]*ind[5][idx^b]*ind[6][idx^c]*ind[7][idx^b^c]
            # sum_{x,a} f(x) g(x+a) = sum f * sum g
            tot+=f.sum()*g.sum()
    return tot
worst=-1e9; info=None
for t in range(ntr):
    r=rng.integers(1,D+1,size=8)
    base=np.array([(idx<rk).astype(float) for rk in r])
    cl=phi(base)
    for p in range(nperm):
        if indep: ind=np.array([base[k][rng.permutation(D)] for k in range(8)])
        else:
            s=rng.permutation(D); ind=base[:,s]
        v=phi(ind)
        if v-cl>worst: worst=v-cl; info=(r.tolist(),cl,v)
print('n',n,'indep' if indep else 'common','worst excess over sorted:',worst,info)
