"""Figures for the notes: line tension from large deviations, disordered Hayden-Preskill,
anticoncentration / stabiliser entropy.  usage: python plot_notes.py [elt] [hp] [magic]"""
import sys, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]            # categorical slots 1-5, fixed order
SEQ = ["#b9d6f6", "#8dbbf0", "#5e9fe8", "#257de0", "#174f8f"]            # one hue, light -> dark
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
which = sys.argv[1:] or ["elt", "hp", "magic"]


def elt_curve(z1, q, npts=400):
    """E_2(v) = v + (1+v)/(2 ln q) I((1-v)/(1+v)) for the geometric step law z_k = z1 (1-z1)^(k-1):
    A(u) = c0 + c1 u/(1 - r u),  I(a) = sup_theta [theta a - ln A(e^theta)]"""
    r = (1 - z1) / q ** 2; c0 = 1 - z1; c1 = z1 * (q * q - 1 + z1) / q ** 2
    A = lambda u: c0 + c1 * u / (1 - r * u)
    mean = lambda u: u * c1 / (1 - r * u) ** 2 / A(u)              # mean of the tilted law
    mu = z1 * q * q / (q * q - 1 + z1); vB = (1 - mu) / (1 + mu)
    vs = np.linspace(-0.98, vB - 1e-6, npts)
    E = []
    for v in vs:
        a = (1 - v) / (1 + v)
        u = brentq(lambda s_: mean((1 - s_) / r) - a, 1e-14, 1 - r)   # s_ = 1 - r u
        u = (1 - u) / r
        E.append(v + (1 + v) / 2 * (a * np.log(u) - np.log(A(u))) / np.log(q))
    return vs, np.array(E), vB


if "elt" in which:
    q = 2
    fig, ax = plt.subplots(figsize=(5.6, 3.9), dpi=200)
    zs = [0.02, 0.05, 0.1, 1 / (q * q + 1)]
    for z1, c in zip(zs, SEQ[1:]):
        vs, E, vB = elt_curve(z1, q)
        ok = E <= 1.0
        ax.plot(vs[ok], E[ok], color=c, lw=2, solid_capstyle="round")
        ax.plot([vB], [vB], marker="o", ms=5, color=c, mec="white", mew=1, zorder=5)
        lab = "Haar: z$_1$ = 1/5" if abs(z1 - 0.2) < 1e-9 else "z$_1$ = %g" % z1
        j = np.argmin(np.abs(vs - (0.0 if z1 < 0.15 else -0.02)))
        ax.annotate(lab, (vs[j], E[j]), xytext=(0, 6 if z1 < 0.15 else -15), textcoords="offset points", ha="center", fontsize=8,
                    bbox=dict(fc="white", ec="none", pad=1))
    v = np.linspace(-0.6, 0.6, 13)
    Ehaar = np.log((q * q + 1) / q) / np.log(q) + ((1 + v) / 2 * np.log((1 + v) / 2) + (1 - v) / 2 * np.log((1 - v) / 2)) / np.log(q)
    ax.plot(v, Ehaar, ls="none", marker="D", ms=4.5, color=INK, mec="white", mew=0.8, zorder=6, label="known Haar result (Nahum et al.)")
    vv = np.linspace(0, 1, 2)
    ax.plot(vv, vv, color=MUTED, lw=1, ls=(0, (4, 3)), label="E = v  (outside the butterfly cone)")
    ax.set_xlim(-1, 1.02); ax.set_ylim(0, 1.05)
    ax.set_xlabel("v = x / t"); ax.set_ylabel("line tension  E$_2$(v)")
    ax.set_title("Rényi-2 line tension from the step distribution (q = 2)", fontsize=9.5, loc="left")
    ax.grid(axis="y", color=GRID, lw=1); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    fig.tight_layout(); fig.savefig("fig_elt.png"); plt.close(fig)

if "hp" in which and os.path.exists("hp_disorder.json"):
    d = json.load(open("hp_disorder.json"))
    Ls = [32, 64, 128, 256, 512]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 3.9), dpi=200)
    for delta, c in (("1", CAT[0]), ("3", CAT[1])):
        typ = [d["%s_%d" % (delta, L)]["Pinf_typ"] for L in Ls]; mean = [d["%s_%d" % (delta, L)]["Pinf_mean"] for L in Ls]
        a.plot(np.sqrt(Ls), typ, color=c, lw=2, marker="o", ms=5, mec="white", mew=1)
        a.plot(np.sqrt(Ls), mean, color=c, lw=2, ls=(0, (4, 3)), marker="s", ms=5, mec="white", mew=1)
        a.annotate("typical, Δ = %s" % delta, (np.sqrt(Ls[3]), typ[3]), xytext=(8, 6), textcoords="offset points", ha="left", fontsize=8)
        a.annotate("mean, Δ = %s" % delta, (np.sqrt(Ls[-1]), mean[-1]), xytext=(-4, 7 if delta == "3" else -13), textcoords="offset points", ha="right", fontsize=8)
    a.plot([], [], color=MUTED, lw=2, marker="o", ms=5, mec="white", label=r"typical  $\exp\langle \ln P\rangle$")
    a.plot([], [], color=MUTED, lw=2, ls=(0, (4, 3)), marker="s", ms=5, mec="white", label=r"mean  $\langle P\rangle$")
    a.set_yscale("log"); a.set_ylim(1e-27, 3); a.set_xlabel(r"$\sqrt{L}$"); a.set_ylabel(r"transmission  $P_D^{\infty}$  (D = right half)")
    a.set_title("Infinite-time transmission: stretched exponential vs power law", fontsize=9.5, loc="left")
    a.grid(axis="y", color=GRID, lw=1); a.set_axisbelow(True); a.legend(frameon=False, fontsize=8, loc="lower left")
    for L, c in zip(Ls, SEQ):
        e = d["1_%d" % L]
        ts = np.array(e["ts"]); y = np.array(e["Pt_mean"]); ok = y > 1e-7
        b.plot(ts[ok], y[ok], color=c, lw=2, solid_capstyle="round")
        b.annotate("L = %d" % L, (ts[ok][-1], y[ok][-1]), xytext=(4, {32: 3, 64: -8}.get(L, -3)), textcoords="offset points", fontsize=8)
    b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(1, 3e13); b.set_ylim(1e-7, 0.3)
    b.set_xlabel("time t"); b.set_ylabel(r"mean transmission  $\langle P_D(t)\rangle$")
    b.set_title("Activated dynamics, Δ = 1 (J = u, u uniform)", fontsize=9.5, loc="left")
    b.grid(axis="y", color=GRID, lw=1); b.set_axisbelow(True)
    fig.tight_layout(); fig.savefig("fig_hp_disorder.png"); plt.close(fig)

if "magic" in which:
    L = next((l for l in (12, 10, 8) if os.path.exists("magic_ac_L%d.json" % l)), None)
    if L:
        d = json.load(open("magic_ac_L%d.json" % L))
        fams = [("haar", "Haar"), ("du", "DU"), ("du2", "DU2 (Kagome)"), ("sheared", "FDU3 (sheared KIM)"), ("czgen", "generic CZ class")]
        fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 3.9), dpi=200)
        mh = np.log2(2 ** L + 3) - 2
        for (k, lab), c in zip(fams, CAT):
            m = np.array(d[k]["mean"]); t = np.arange(len(m))
            a.plot(t[1:], m[1:, 0], color=c, lw=2, label=lab, solid_capstyle="round")
            gap = np.maximum(mh - m[:, 1], 1e-4)
            b.plot(t[1:], gap[1:], color=c, lw=2, label=lab, solid_capstyle="round")
        a.axhline(2 * 2 ** L / (2 ** L + 1), color=MUTED, lw=1, ls=(0, (4, 3)))
        a.annotate("Porter–Thomas", (len(m) - 1, 2), xytext=(0, 5), textcoords="offset points", ha="right", fontsize=8, color=INK)
        a.set_yscale("log"); a.set_ylim(0.9, 40); a.set_xlabel("layers t"); a.set_ylabel("2$^L$ Σ$_x$ p(x)$^2$")
        a.set_title("Collision probability from |0…0⟩, L = %d" % L, fontsize=9.5, loc="left")
        a.grid(axis="y", color=GRID, lw=1); a.set_axisbelow(True); a.legend(frameon=False, fontsize=8, loc="upper right")
        b.set_yscale("log"); b.set_ylim(3e-3, 15); b.set_xlabel("layers t"); b.set_ylabel("M$_2^{Haar}$ − M$_2$(t)")
        b.set_title("Stabiliser-entropy deficit, L = %d" % L, fontsize=9.5, loc="left")
        b.grid(axis="y", color=GRID, lw=1); b.set_axisbelow(True); b.legend(frameon=False, fontsize=8, loc="upper right")
        fig.tight_layout(); fig.savefig("fig_magic.png"); plt.close(fig)
