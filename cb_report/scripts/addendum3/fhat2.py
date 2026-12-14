# full spectrum (dense) of Fhat on Lambda^N C^D
import sys, itertools, numpy as np
from scipy.sparse import coo_matrix
n=int(sys.argv[1]); N=int(sys.argv[2]); D=2**n
confs=list(itertools.combinations(range(D),N)); idx={c:i for i,c in enumerate(confs)}
def sort_sign(seq):
    seq=list(seq); s=1
    for i in range(len(seq)):
        for j in range(len(seq)-1-i):
            if seq[j]>seq[j+1]:
                seq[j],seq[j+1]=seq[j+1],seq[j]; s=-s
    return s,tuple(seq)
rows=[];cols=[];vals=[]
for B in confs:
    bi=idx[B]
    for pos in itertools.combinations(range(N),4):
        s=0
        for p in pos: s^=B[p]
        newB=list(B)
        for p in pos: newB[p]=B[p]^s
        if len(set(newB))<N: continue
        sg,nb=sort_sign(newB)
        rows.append(idx[nb]);cols.append(bi);vals.append(sg)
M=coo_matrix((vals,(rows,cols)),shape=(len(confs),len(confs))).toarray().astype(np.float32)
w=np.linalg.eigvalsh(M.astype(np.float64))
v,c=np.unique(np.round(w,6),return_counts=True)
print('n',n,'N',N,'dim',len(confs),'spectrum',list(zip(v.tolist(),c.tolist())))
