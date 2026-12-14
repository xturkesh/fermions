# (Pair): E*_{2L}({|a_i +- b_pi(i)|}) >= 8 [E*_L(a)+E*_L(b)]   for all pairings pi
import numpy as np, itertools
rng=np.random.default_rng(0)
def E(s):
    s=np.sort(np.abs(s))[::-1]; L=1
    while L<len(s): L*=2
    v=np.zeros(L); v[:len(s)]=s
    H=np.array([[(-1)**bin(i&j).count('1') for j in range(L)] for i in range(L)],dtype=float)
    return ((H@v)**4).sum()/L
for L in (2,4,8):
    worst=1e9
    for tr in range(30000):
        t=rng.integers(0,3)
        if t==0: a=rng.random(L); b=rng.random(L)
        elif t==1:
            a=np.zeros(L); a[:rng.integers(1,L+1)]=1; b=np.zeros(L); b[:rng.integers(1,L+1)]=1
        else: a=rng.random(L)**3; b=rng.random(L)**3*rng.random()
        p=rng.permutation(L); c=b[p]
        f=np.concatenate([a+c,a-c])
        r=E(f)/(8*(E(a)+E(b)))
        worst=min(worst,r)
        if r<1-1e-9: print('VIOL',L,a,b,p,r); break
    print('L',L,'min ratio',worst,flush=True)
# exhaustive for indicator vectors L=8
L=8; worst=1e9
for ra in range(1,9):
    for rb in range(1,9):
        a=np.zeros(L); a[:ra]=1
        for C in itertools.combinations(range(L),rb):
            c=np.zeros(L); c[list(C)]=1
            f=np.concatenate([a+c,a-c]); b=np.zeros(L); b[:rb]=1
            r=E(f)/(8*(E(a)+E(b)))
            if r<worst: worst=r; arg=(ra,rb,C)
print('indicator L=8 min ratio',worst,arg)
