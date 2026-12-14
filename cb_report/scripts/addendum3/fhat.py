# Operator Fhat = dGamma_4(F_4) on Lambda^N C^D :  e_B -> sum_{A subset B, |A|=4, (s_A+A) cap (B\A) = empty} sign * e_{(B\A) u (s_A+A)}
# F_4 e_{x1}^..^e_{x4} = e_{x1+s}^..^e_{x4+s}.  Compute extreme eigenvalues; conjecture lam_max = Pi(N).
import sys, itertools, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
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
M=coo_matrix((vals,(rows,cols)),shape=(len(confs),len(confs))).tocsr()
print('dim',len(confs),'symmetric?',abs(M-M.T).max(),'trace',M.diagonal().sum(),flush=True)
if len(confs)<=3000:
    w=np.linalg.eigvalsh(M.toarray())
    vals_,cnt=np.unique(np.round(w,8),return_counts=True)
    print('spectrum',list(zip(vals_,cnt)))
else:
    wmax=eigsh(M.asfptype(),k=3,which='LA',return_eigenvectors=False)
    wmin=eigsh(M.asfptype(),k=3,which='SA',return_eigenvectors=False)
    print('top',np.sort(wmax)[::-1],'bottom',np.sort(wmin))
