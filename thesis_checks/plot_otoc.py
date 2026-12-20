"""Figure for the Chapter-2 check: exact OTOC of the dense Floquet circuit versus the
MCS-projected theory solved to all orders (random-walk formula)."""
import json, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from otoc_mcs import otoc_walk, q

d = json.load(open('otoc_check_results.json'))
eps = '0.4'
z = np.array(d[eps]['z'])
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
SEQ = ["#9cc3f1", "#5e9fe8", "#257de0", "#174f8f"]          # one hue, light -> dark (n = 1..4)
CAT = ["#257de0", "#f47230", "#00b894"]                     # categorical slots 1-3

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 3.9), dpi=200)

for k, n in enumerate(('1', '2', '3', '4')):
    ex, pr = map(np.array, d[eps]['res'][n])
    m = np.arange(1, len(ex) + 1)
    a.plot(m, ex, color=SEQ[k], lw=2, solid_capstyle="round", zorder=2)
    a.plot(m, pr, color=INK, lw=1, ls=(0, (4, 3)), zorder=3)
    i = np.argmax(ex[20:] > 0.62) + 20
    a.annotate("n = %s" % n, (m[i], ex[i]), xytext=(7, -12), textcoords="offset points", fontsize=8.5, color=INK, bbox=dict(fc="white", ec="none", pad=1.2), zorder=6)
a.plot([], [], color=SEQ[2], lw=2, label="exact OTOC, dense Floquet circuit")
a.plot([], [], color=INK, lw=1, ls=(0, (4, 3)), label="projected theory, all step sizes (this work)")
a.set_xlim(0, 420); a.set_ylim(-0.45, 1.05)
a.set_xlabel("m = (t + x)/2   (steps along the light cone)")
a.set_ylabel("OTOC  C$^{+}$(n, m)")
a.set_title("Front at fixed distance n from the light cone  (q = 2, ε = 0.4)", fontsize=9.5, loc="left")
a.axhline(0, color=GRID, lw=1, zorder=0); a.axhline(1, color=GRID, lw=1, zorder=0)
a.legend(frameon=False, loc="lower right", fontsize=8)

rows = {}
for n in ('1', '2', '3', '4'):
    ex, pr = map(np.array, d[eps]['res'][n]); n_ = int(n); M = len(ex); s = M // 10
    hc = lambda c: (lambda i: i + (0.5 - c[i - 1]) / (c[i] - c[i - 1]) + 1)(s + np.argmax(np.asarray(c)[s:] > 0.5))
    p1 = np.array([1 - z[0], z[0]]); p2 = np.array([1 - z[0], (q * q * z[0] - z[1]) / q ** 2, z[1] / q ** 2])
    rows[n_] = (hc(ex), hc(pr), hc([otoc_walk(p2, n_, mm) for mm in range(1, M + 1)]),
                hc([otoc_walk(p1, n_, mm) for mm in range(1, M + 1)]))
ns = np.array(sorted(rows)); R = np.array([rows[n] for n in ns])
for col, lab, c in ((1, "all step sizes (this work)", CAT[0]), (2, "2-step truncation (thesis)", CAT[1]), (3, "1-step truncation (thesis)", CAT[2])):
    b.plot(ns, R[:, col], color=c, lw=2, marker="o", ms=5, mec="white", mew=1, label=lab)
    b.annotate(lab.split(" (")[0], (ns[-1], R[-1, col]), xytext=(7, {1: -11, 2: 3, 3: -3}[col]), textcoords="offset points", fontsize=8, color=INK)
b.plot(ns, R[:, 0], color=INK, lw=0, marker="D", ms=6, mec="white", mew=1, label="exact (dense Floquet circuit)", zorder=5)
b.set_xticks(ns); b.set_xlim(0.7, 5.6); b.set_ylim(0, 260)
b.set_xlabel("distance n from the light cone"); b.set_ylabel("m where the OTOC crosses 1/2")
b.set_title("Front position: truncations versus the exact resummation", fontsize=9.5, loc="left")
b.grid(axis="y", color=GRID, lw=1); b.set_axisbelow(True)
b.legend(frameon=False, loc="upper left", fontsize=8)
fig.tight_layout()
fig.savefig("fig_otoc_check.png")
print(np.round(R, 1))
