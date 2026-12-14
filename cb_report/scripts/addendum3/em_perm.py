# Is the sorted classical arrangement majorizing the other classical arrangements (permutations of mu)?
import sys, itertools, numpy as np
n=int(sys.argv[1]); ntr=int(sys.argv[2]); rng=np.random.default_rng(0); D=2**n
H=np.array([[(-1)**bin(a&b).count('1') for b in range(D)] for a in range(D)],dtype=float)
def pcl(y):
    # classical distribution: values yhat_a(c)^2/D^2... p(X^aZ^b x X^aZ^b') = (sum_x (-1)^{(b+b').x} y_x y_{x+a})^2 / D^2, multiplicity D for each (a,c)
    vals=[]
    for a in range(D):
        f=np.array([y[x]*y[x^a] for x in range(D)])
        fh=H@f
        vals+=list(fh**2/D**2)*D
    return np.sort(np.array(vals))[::-1]
worst=-1; info=None
for t in range(ntr):
    mu=np.sort(rng.random(D))[::-1]; mu/=np.linalg.norm(mu)
    pc=np.cumsum(pcl(mu))
    perms=itertools.permutations(range(D)) if D<=4 else [rng.permutation(D) for _ in range(300)]
    for s in perms:
        q=np.cumsum(pcl(mu[list(s)]))
        d=np.max(q-pc)
        if d>worst: worst=d; info=(mu.copy(),s,int(np.argmax(q-pc))+1)
print('n',n,'worst partial-sum excess of a permuted classical arrangement over the sorted one:',worst)
print(info)
