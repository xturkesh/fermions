"""
Butterfly velocity and diffusion constant beyond the MCS projection, from the exact step function
a(u) = z_2 (1 + sum_j alpha_j u^j) of otoc_jordan.py (notes, Sec. 3.7):
    mu = a'(1)/a(1),  sigma^2 = a''(1)/a(1) + mu - mu^2,  v_B = (1 - mu)/(1 + mu),  D = sigma^2 (1 + v_B)^3 / 2.
The alpha_j are known up to j = J; the tail is extrapolated geometrically and the result is given
for J and J - 1 to show the sensitivity.  Only meaningful close to the dual-unitary point, where the
alpha_j are positive and decay fast.            usage: python otoc_jordan_vb.py
"""
import json, glob, re
import numpy as np
import otoc_q as O
import otoc_jordan as J


def moments(alpha, z2, Jcut):
    a = np.array(alpha[:Jcut]); r = a[-1] / a[-2]; j = np.arange(1, Jcut + 1)
    s0 = a.sum() + a[-1] * r / (1 - r)
    s1 = (j * a).sum() + a[-1] * (Jcut * r / (1 - r) + r / (1 - r) ** 2)
    s2 = (j * j * a).sum() + a[-1] * (Jcut ** 2 * r / (1 - r) + 2 * Jcut * r / (1 - r) ** 2 + r * (1 + r) / (1 - r) ** 3)
    norm = z2 * (1 + s0); mu = z2 * s1 / norm; var = z2 * s2 / norm - mu ** 2
    vB = (1 - mu) / (1 + mu)
    return norm, mu, vB, var * (1 + vB) ** 3 / 2


if __name__ == "__main__":
    for fn in sorted(glob.glob("otoc_jordan_eps*_n*.json")):
        d = json.load(open(fn)); name = d["name"]
        U, q, _, _ = J.gate_by_name(name)
        z = O.z_coeffs(O.B_coeffs(U, q, 300), q)
        vBp, Dp, mup, _ = O.vB_D(z, q)
        Jn = len(d["alpha"])
        n1, m1, v1, D1 = moments(d["alpha"], d["z2"], Jn - 1)
        n2, m2, v2, D2 = moments(d["alpha"], d["z2"], Jn)
        print("%s (alpha_j up to j = %d):" % (name, Jn))
        print("    projected theory, all orders : mu = %.7f   v_B = %.6f   D = %.5f" % (mup, vBp, Dp))
        print("    exact structure, tail from J-1: mu = %.7f   v_B = %.6f   D = %.5f   a(1) = %.7f" % (m1, v1, D1, n1))
        print("    exact structure, tail from J  : mu = %.7f   v_B = %.6f   D = %.5f   a(1) = %.7f" % (m2, v2, D2, n2))
        print("    1 - v_B changes by %+.2f%% and D by %+.2f%% with respect to the projection; truncation uncertainty of v_B about %.0e"
              % (100 * ((1 - v2) / (1 - vBp) - 1), 100 * (D2 / Dp - 1), abs(v2 - v1)))
