# Classical check of MAJ-K: eigenvalues {c_y(a,b)} for permuted arrangements y of mu vs sorted arrangement.
import sys, itertools, numpy as np
n=int(sys.argv[1]); ntr=int(sys.argv[2]); mode=sys.argv[3] if len(sys.argv)>3 else 'rand'; rng=np.random.default_rng(0); D=2**n
idx=np.arange(D)
def cvals(y):
    out=[]
    for a in range(D):
        ya=y[idx^a]
        for b in range(D):
            out.append(np.sum(y*ya*y[idx^b]*ya[idx^b]))
    return np.sort(np.array(out))[::-1]
worst=-1; info=None
for t in range(ntr):
    if mode=='rand': mu=np.sort(rng.random(D))[::-1]
    elif mode=='geo': mu=rng.uniform(0.3,0.95)**np.arange(D)
    else:
        k=rng.integers(1,D+1); mu=np.zeros(D); mu[:k]=1
    mu/=np.linalg.norm(mu)
    pc=np.cumsum(cvals(mu))
    perms=itertools.permutations(range(D)) if D<=4 else [rng.permutation(D) for _ in range(400)]
    for s in perms:
        q=np.cumsum(cvals(mu[list(s)]))
        d=np.max(q-pc)
        if d>worst: worst=d; info=(mu.copy(),s,int(np.argmax(q-pc))+1)
print('n',n,mode,'worst partial-sum excess (eigenvalue version, classical permutations):',worst); print(info)
