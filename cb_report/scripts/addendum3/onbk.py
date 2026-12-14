# build T_k (sum of weight-k transvections) on oriented ONBs, save sparse matrices
import sys, itertools, numpy as np, scipy.sparse as sp
N=int(sys.argv[1]); ks=[int(a) for a in sys.argv[2:]]
A=np.load('onb_A_%d.npy'%N); n=A.shape[0]
rng=np.random.default_rng(1)
mult=rng.integers(1,2**63-1,size=N,dtype=np.uint64)|np.uint64(1)
def key(A):
    h=np.zeros(A.shape[0],dtype=np.uint64)
    for j in range(N):
        h=(h*np.uint64(0x9E3779B97F4A7C15))^(A[:,j]*mult[j]+np.uint64(j+1))
        h^=(h>>np.uint64(29))
    return h
allk=key(A); order=np.argsort(allk); sk=allk[order]
for k in ks:
    rows=[];cols=[];vals=[]
    for K in itertools.combinations(range(N),k):
        s=np.zeros(n,dtype=np.uint64)
        for j in K: s^=A[:,j]
        G=A.copy()
        for j in K: G[:,j]^=s
        inv=np.zeros(n,dtype=np.int64)
        for a in range(N):
            for b in range(a+1,N):
                inv+=(G[:,a]>G[:,b])
        G.sort(axis=1)
        kk=key(G); pos=np.searchsorted(sk,kk); assert np.all(sk[pos]==kk)
        rows.append(order[pos]); cols.append(np.arange(n)); vals.append((1-2*(inv&1)).astype(np.float64))
    M=sp.coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(n,n)).tocsr()
    sp.save_npz('onb_T%d_%d.npz'%(k,N),M)
    print('T',k,'nnz',M.nnz,'sym',abs(M-M.T).max(),flush=True)
