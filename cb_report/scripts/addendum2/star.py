# Test of the classical inequality (STAR) for the plane level:
#   sum_{c even} Nsoft(alpha^{c_1}_1..alpha^{c_4}_4) + 8 Nsoft(gamma_1..gamma_4)  <=  N_n(r_1..r_4)
# alpha^0_i = sorted cos^2(theta_ij), alpha^1_i = sorted sin^2, gamma_i = sorted cos*sin (Halmos angles of projector i)
import numpy as np, itertools, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def conv(f,g):
    d=len(f); idx=np.arange(d); return np.array([np.sum(f*g[idx^a]) for a in range(d)])
def Nsoft(f1,f2,f3,f4): return float(np.sum(conv(f1,f2)*conv(f3,f4)))
def Ncl(rs,D):
    fs=[(np.arange(D)<r).astype(float) for r in rs]; return Nsoft(*fs)
EVEN=[c for c in itertools.product((0,1),repeat=4) if sum(c)%2==0]
def lhs(th_list,dp):
    # th_list[i] = array of r_i angles in [0,pi/2]
    al=[[None,None] for _ in range(4)]; ga=[None]*4
    for i,th in enumerate(th_list):
        c2=np.cos(th)**2; s2=np.sin(th)**2; cs=np.cos(th)*np.sin(th)
        def pad(v):
            v=np.sort(v)[::-1]; v=v[:dp] if len(v)>=dp else np.concatenate([v,np.zeros(dp-len(v))]); return v
        # entries beyond dp must be zero by the rank constraints (checked by construction)
        al[i][0]=pad(c2); al[i][1]=pad(s2); ga[i]=pad(cs)
    tot=sum(Nsoft(al[0][c[0]],al[1][c[1]],al[2][c[2]],al[3][c[3]]) for c in EVEN)
    return tot+8*Nsoft(*ga)
def random_angles(r,dp,mode):
    # p pure-A (theta=0), q pure-B (theta=pi/2), g generic ; g+p<=dp, g+q<=dp
    while True:
        g=rng.integers(0,min(r,dp)+1); p=rng.integers(0,r-g+1); q=r-g-p
        if g+p<=dp and g+q<=dp: break
    if mode==0: gen=rng.uniform(0,np.pi/2,size=g)
    elif mode==1: gen=rng.choice([np.pi/8,np.pi/4,3*np.pi/8,0.2,1.3],size=g)
    else: gen=np.full(g,rng.uniform(0,np.pi/2))
    return np.concatenate([np.zeros(p),gen,np.full(q,np.pi/2)])
worst=-1e9; wcase=None; nviol=0; ntest=0
for m in (1,2,3):
    dp=2**m; D=2*dp
    for trial in range(int(sys.argv[2]) if len(sys.argv)>2 else 4000):
        same=rng.random()<0.3
        if same:
            r=rng.integers(1,D+1); a=random_angles(r,dp,rng.integers(0,3)); ths=[a]*4; rs=[r]*4
        else:
            rs=[rng.integers(1,D+1) for _ in range(4)]; ths=[random_angles(r,dp,rng.integers(0,3)) for r in rs]
        L=lhs(ths,dp); R=Ncl(rs,D); ntest+=1
        if L-R>worst: worst=L-R; wcase=(m,rs,[np.round(t,4).tolist() for t in ths],L,R)
        if L>R+1e-9: nviol+=1
print('tests',ntest,'violations',nviol,'worst L-R',worst); print(wcase)
