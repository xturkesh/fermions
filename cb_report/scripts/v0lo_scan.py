import numpy as np, sys, time
from v0lo import *
r = np.array([int(c) for c in sys.argv[1]]); N = Ncl(r, 4)
rng = np.random.default_rng(int(sys.argv[2]))
mode = sys.argv[3]
tests = []
if mode == "struct":
    for t in [0.05, 0.15, 0.3, 0.5, np.pi/4, 1.0, 1.3, 1.5]:
        tests.append(("all=%.3f" % t, np.full(16, t)))
    for t in [0.05, 0.2, 0.5]:
        th = np.full((8, 2), np.pi/4); th[0, :] = t; tests.append(("site0=%.2f others pi/4" % t, th.ravel()))
        th = np.full((8, 2), np.pi/4); th[[0, 1, 2, 3], :] = t; tests.append(("plane=%.2f others pi/4" % t, th.ravel()))
        th = np.full((8, 2), t); th[0, :] = np.pi/4; tests.append(("site0=pi/4 others %.2f" % t, th.ravel()))
        th = np.full((8, 2), t); th[[0, 1, 2, 3], :] = np.pi/2 - t; tests.append(("plane=pi/2-%.2f others %.2f" % (t, t), th.ravel()))
        th = np.full((8, 2), t); th[0, :] = np.pi/2 - t; tests.append(("site0=pi/2-%.2f others %.2f" % (t, t), th.ravel()))
else:
    for k in range(int(sys.argv[4])):
        typ = k % 3
        if typ == 0: th = rng.uniform(0, np.pi/2, size=16)
        elif typ == 1: th = rng.choice([0.0, np.pi/2], size=16) + rng.normal(0, 0.15, size=16)
        else: th = rng.choice([0.0, np.pi/4, np.pi/2], size=16) + rng.normal(0, 0.1, size=16)
        th = np.clip(th, 0, np.pi/2)
        tests.append(("rand%d" % k, th))
worst = -1
for name, th in tests:
    t0 = time.time()
    val, mu = solve_mu(Mmat(r, th))
    worst = max(worst, val)
    print(name, " max_mu V0 =", round(val, 6), " N =", N, " time", round(time.time() - t0, 1), flush=True)
print("WORST", worst, "N", N)
