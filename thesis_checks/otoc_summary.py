"""Summary numbers for the Chapter-2 check (uses otoc_check_results.json)."""
import json, numpy as np
from math import erf
from otoc_mcs import *

d = json.load(open('otoc_check_results.json'))

def half_crossing(c, start):
    """first m >= start with c > 1/2 (linear interpolation)"""
    c = np.asarray(c)
    i = start + np.argmax(c[start:] > 0.5)
    return i + (0.5 - c[i - 1]) / (c[i] - c[i - 1])        # index i <-> m = i+1

print("half-crossing time m_1/2 of C^+(n,m) at fixed distance n from the light cone")
print("%5s %2s | %9s | %9s %9s %9s" % ("eps", "n", "exact", "all-steps", "2-step", "1-step"))
for eps in d:
    z = np.array(d[eps]['z'])
    zfull = z_coeffs(np.array([0.0]))  # placeholder
    for n in sorted(d[eps]['res'], key=int):
        ex, pr = map(np.array, d[eps]['res'][n]); n_ = int(n); M = len(ex)
        p1 = np.array([1 - z[0], z[0]])
        p2 = np.array([1 - z[0], (q * q * z[0] - z[1]) / q ** 2, z[1] / q ** 2])
        c1 = [otoc_walk(p1, n_, m) for m in range(1, M + 1)]
        c2 = [otoc_walk(p2, n_, m) for m in range(1, M + 1)]
        s = M // 10
        print("%5s %2s | %9.1f | %9.1f %9.1f %9.1f" % (eps, n, half_crossing(ex, s) + 1, half_crossing(pr, s) + 1,
                                                    half_crossing(c2, s) + 1, half_crossing(c1, s) + 1))

# erf fit of the projected front at late time: check D = sigma^2 (1+v_B)^3 / 2
print("\ncheck of closed forms against the front of the projected OTOC at t = 40000")
for eps in d:
    z = np.array(d[eps]['z'])
    # geometric continuation of z_k (z_k = z_40 r^(k-40)), harmless since weights are q^{-2k}
    r = z[-1] / z[-2]; z = np.concatenate([z, z[-1] * r ** np.arange(1, 400)])
    p = step_distribution(z, 300)
    vB, D, mu, var = vB_D_exact(z)
    t = 40000
    xs = np.arange(int(vB * t - 6 * np.sqrt(D * t)), int(vB * t + 6 * np.sqrt(D * t)), 2)
    xs = xs + ((t - xs[0]) % 2)                      # t-x even
    C = []
    cache = {}
    for x in xs:
        n, m = (t - x + 2) // 2, (t + x) // 2
        if m not in cache:
            cache[m] = walk_distribution(p, m, int((t - xs[0] + 2) // 2) + 2)
        dist = cache[m]
        C.append(1 - dist[:n].sum() - dist[n - 1] / (q * q - 1))
    C = np.array(C)
    pred = np.array([0.5 * (1 + erf((x - vB * t) / np.sqrt(2 * D * t))) for x in xs])
    # moments of dC/dx give the measured centre and width
    w = np.diff(C); xm = (xs[1:] + xs[:-1]) / 2
    c0 = (w * xm).sum() / w.sum(); s2 = (w * (xm - c0) ** 2).sum() / w.sum()
    print("eps %s: v_B closed form %.6f, measured %.6f | D closed form %.5f, measured %.5f | max|C-erf| %.4f"
          % (eps, vB, c0 / t, D, s2 / t, np.abs(C - pred).max()))

# Haar check: z_1 = 1/(q^2+1), z_k geometric  ->  v_B = (q^2-1)/(q^2+1), D = 4 q^2/(q^2+1)^2
for qq in (2, 3, 5):
    z1 = 1 / (qq * qq + 1); k = np.arange(1, 2000)
    z = z1 * (1 - z1) ** (k - 1); w = z / qq ** (2.0 * (k - 1))
    mu = w.sum(); var = ((2 * k - 1) * w).sum() - mu ** 2; vB = (1 - mu) / (1 + mu)
    print("Haar q=%d: formula v_B=%.8f (exact %.8f), D=%.8f (exact %.8f)"
          % (qq, vB, (qq * qq - 1) / (qq * qq + 1), var * (1 + vB) ** 3 / 2, 4 * qq * qq / (qq * qq + 1) ** 2))
