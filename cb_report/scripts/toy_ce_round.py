import numpy as np, itertools
from toy4 import *
K = 2; m = 2
A, rhs = make_boxes(K, 1)
types = [[2, 1], [2, 1], [1, 0], [1, 1]]
th = np.load('toy_viol_th.npy'); mu = np.load('toy_viol_mu.npy')
thr = np.round(th / np.pi, 4) * np.pi
mur = np.floor(np.maximum(mu, 0) * 1e4) / 1e4
viol = max((A @ mur[e] - rhs).max() for e in range(NC))
val = v0val(types, thr, K, mur)
print("rounded data: max box violation", viol, " V0 =", val, " N =", Nq((3,3,1,2), 2), " masses", mur.sum(1))
print("angles/pi used:", (thr/np.pi).tolist())
np.set_printoptions(linewidth=250, precision=4, suppress=True)
print("CODE rows:", ["".join(map(str,c)) for c in CODE])
print("j columns:", ["".join(map(str,j)) for j in itertools.product(range(2), repeat=4)])
for e in range(NC): print("".join(map(str,CODE[e])), " & ".join("%.4f" % x for x in mur[e]))
# list all boxes with their rhs for documentation
sizes = np.asarray(A.sum(1)).ravel()
print("number of boxes", A.shape[0])
