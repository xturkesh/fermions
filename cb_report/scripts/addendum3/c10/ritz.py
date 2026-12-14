import numpy as np,sys
d=np.loadtxt(sys.argv[1]); a=d[:,0]; b=d[:-1,1]
T=np.diag(a)+np.diag(b,1)+np.diag(b,-1); ev,V=np.linalg.eigh(T)
w=V[0,:]**2
print('steps',len(a),'top Ritz',np.round(ev[-6:],6),'weights',np.round(w[-6:],8)); print('bottom',np.round(ev[:3],6))
