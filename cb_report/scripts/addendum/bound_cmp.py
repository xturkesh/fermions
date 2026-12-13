import numpy as np
rng=np.random.default_rng(0)
def g(mu):
    D=len(mu); tot=0.0
    idx=np.arange(D)
    for a in range(D):
        ma=mu*mu[idx^a]
        for b in range(D):
            tot+=np.sum(ma*ma[idx^b])**2
    return tot
def bound(mu):
    ms=np.sort(mu)[::-1]; s4=np.sum(ms**4)
    m1=sum(ms[2*i]*ms[2*i+1] for i in range(len(ms)//2)); m1sq=sum((ms[2*i]*ms[2*i+1])**2 for i in range(len(ms)//2))
    return s4**2+(2*m1sq+4*m1**2)*(1-s4), s4+4*m1**2*(1-s4)
def pad(mu):
    D=1
    while D<len(mu): D*=2
    out=np.zeros(D); out[:len(mu)]=mu; return out
print('flat spectra: r, g, new bound B, B-g, min(1,1.49g,g+1/6)')
for r in [2,3,4,5,6,7,8,9,11,13,15,16,17,24,31]:
    mu=pad(np.ones(r)/np.sqrt(r)); G=g(mu); B,B0=bound(mu)
    print(r, round(G,4), round(B,4), round(B-G,4), round(min(1,1.49*G,G+1/6),4))
print('random spectra (rank r): fraction with B < min(1,1.49 g, g+1/6); mean and max of B-g')
for r in [2,3,4,5,8,12,16]:
    better=0; diffs=[]
    for t in range(300):
        mu=np.sort(rng.random(r)**rng.choice([0.5,1,2,4]))[::-1]; mu/=np.linalg.norm(mu); mu=pad(mu)
        G=g(mu); B,B0=bound(mu); ref=min(1,1.49*G,G+1/6)
        better+=B<ref-1e-12; diffs.append(B-G)
    print(r, better/300, round(float(np.mean(diffs)),4), round(float(np.max(diffs)),4), 'min diff',round(float(np.min(diffs)),6))
