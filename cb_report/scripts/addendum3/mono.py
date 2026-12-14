import numpy as np
D=64
bad=0
for r1 in range(1,D+1):
    for r2 in range(1,D+1):
        c=[sum(1 for x in range(r1) if (x^a)<r2) for a in range(D)]
        for a in range(D-1):
            if c[a]<c[a+1]:
                bad+=1
                if bad<10: print('violation r1,r2,a',r1,r2,a,c[a],c[a+1])
print('violations',bad)
