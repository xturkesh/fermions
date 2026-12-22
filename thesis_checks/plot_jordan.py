"""Figure for the notes: exact OTOC versus the exact asymptotic random-walk form (Jordan chain of the
light-cone transfer matrix) and versus the projected theory.  usage: python plot_jordan.py"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
SEQ = ["#b9d6f6", "#8dbbf0", "#5e9fe8", "#257de0", "#174f8f"]            # one hue, light -> dark (n = 1..5)
ORANGE = "#f47230"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})

d = json.load(open("otoc_jordan_haar0_n5.json"))
fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.9), dpi=200)
for n in range(1, 6):
    c = d["curves"][str(n)]
    ms = np.array(c["ms"]); ex = np.array(c["exact"]); asy = np.array(c["asym"]); pr = np.array(c["proj"])
    sel = (ms <= 45) & (ms >= n + 1)                        # beyond the first causal region m <= n
    a.plot(ms[sel], pr[sel], color=ORANGE, lw=1.3, ls=(0, (4, 3)), alpha=0.9, zorder=2)
    a.plot(ms[sel], asy[sel], color=SEQ[n - 1], lw=2.2, solid_capstyle="round", zorder=3)
    a.plot(ms[sel], ex[sel], ls="none", marker="o", ms=3.0, color=INK, mec="white", mew=0.5, zorder=4)
    dev = np.abs(ex - asy)
    b.plot(ms[dev > 1e-16], dev[dev > 1e-16], color=SEQ[n - 1], lw=2, solid_capstyle="round")
    ih = int(np.argmin(np.abs(ms - c["mhalf"])))
    b.plot([ms[ih]], [dev[ih]], marker="o", ms=6.5, color=SEQ[n - 1], mec="white", mew=1.2, zorder=5)
    b.plot([ms[ih]], [abs(ex[ih] - pr[ih])], marker="s", ms=5.5, color=ORANGE, mec="white", mew=1.0, zorder=5)
a.annotate("n = 1", (7.2, 0.62), xytext=(-30, 8), textcoords="offset points", fontsize=8, color=SEQ[2])
a.annotate("n = 5", (26.5, 0.62), xytext=(8, -12), textcoords="offset points", fontsize=8, color=SEQ[4])
a.plot([], [], ls="none", marker="o", ms=3.5, color=INK, label="exact (full transfer matrix)")
a.plot([], [], color=SEQ[3], lw=2.2, label="exact asymptotic form, this work")
a.plot([], [], color=ORANGE, lw=1.3, ls=(0, (4, 3)), label="projected theory")
a.set_ylim(-0.08, 1.06); a.set_xlim(0, 45.5)
a.set_xlabel("m  (steps along the light cone)"); a.set_ylabel("OTOC  C(n, m)")
a.set_title("Generic Haar-random gate, far from dual unitarity (z$_1$ = %.2f)" % d["z"][0], fontsize=9.5, loc="left")
a.grid(axis="y", color=GRID, lw=0.8); a.set_axisbelow(True)
a.legend(frameon=False, fontsize=8, loc="lower right")
b.annotate("projected theory,\nat the front (C = 1/2)", (23, 0.085), xytext=(10, -2), textcoords="offset points", fontsize=8, color=ORANGE, va="center")
b.annotate("exact asymptotic form,\nat the front", (23, 6.2e-7), xytext=(12, 14), textcoords="offset points", fontsize=8, color=SEQ[4], va="center")
b.annotate("n = 1", (17, 1e-9), xytext=(-34, -2), textcoords="offset points", fontsize=8, color=SEQ[1])
b.annotate("n = 5", (46, 1e-9), xytext=(6, 2), textcoords="offset points", fontsize=8, color=SEQ[4])
b.set_yscale("log"); b.set_ylim(1e-15, 3); b.set_xlim(0, 75)
b.set_xlabel("m"); b.set_ylabel("|exact $-$ asymptotic form|")
b.set_title("The error decays exponentially in m", fontsize=9.5, loc="left")
b.grid(axis="y", color=GRID, lw=0.8); b.set_axisbelow(True)
fig.tight_layout(); fig.savefig("fig_jordan.png"); plt.close(fig)
print("fig_jordan.png written")
