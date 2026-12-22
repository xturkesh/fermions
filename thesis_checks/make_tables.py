"""Generate the LaTeX tables of notes/note.tex from the result files (run from thesis_checks/)."""
import json, os, re, glob
from fractions import Fraction
import numpy as np

OUT = "notes"
def w(name, s):
    open(os.path.join(OUT, name), "w").write(s)

def sci(x):
    a, b = ("%.1e" % x).split("e")
    return r"$%s\cdot10^{%d}$" % (a, int(b))

def frac(v):
    v = Fraction(v)
    if v.denominator == 1:
        return "%d" % v.numerator
    sign = "-" if v < 0 else ""
    return r"%s\tfrac{%d}{%d}" % (sign, abs(v.numerator), v.denominator)

# ---------------------------------------------------------------- OTOC front positions
import otoc_mcs as M2, otoc_q as OQ
def half(c, s):
    c = np.asarray(c); i = s + np.argmax(c[s:] > 0.5)
    return i + (0.5 - c[i - 1]) / (c[i] - c[i - 1]) + 1
rows = []
d = json.load(open("otoc_check_results.json"))
for eps in ("0.2", "0.4", "0.6"):
    z = np.array(d[eps]["z"])
    for n in ("2", "3", "4"):
        ex, pr = map(np.array, d[eps]["res"][n]); n_ = int(n); Mx = len(ex); s = Mx // 10
        p1 = np.array([1 - z[0], z[0]]); p2 = np.array([1 - z[0], (4 * z[0] - z[1]) / 4, z[1] / 4])
        c1 = [M2.otoc_walk(p1, n_, m) for m in range(1, Mx + 1)]; c2 = [M2.otoc_walk(p2, n_, m) for m in range(1, Mx + 1)]
        rows.append((2, eps, n_, half(ex, s), half(pr, s), half(c2, s), half(c1, s)))
q3max = None
if os.path.exists("otoc_check_q3.json"):
    d3 = json.load(open("otoc_check_q3.json")); q3max = 0
    for eps in d3:
        z = np.array(d3[eps]["z"])
        for n in sorted(d3[eps]["res"], key=int):
            ex, pr = map(np.array, d3[eps]["res"][n]); n_ = int(n); Mx = len(ex); s = Mx // 10
            q3max = max(q3max, np.abs(ex - pr)[s:].max())
            if n_ == 1 or ex[-1] < 0.6:
                continue
            p1 = np.array([1 - z[0], z[0]]); p2 = np.array([1 - z[0], (9 * z[0] - z[1]) / 9, z[1] / 9])
            c1 = [OQ.otoc_walk(p1, 3, n_, m) for m in range(1, Mx + 1)]; c2 = [OQ.otoc_walk(p2, 3, n_, m) for m in range(1, Mx + 1)]
            rows.append((3, eps, n_, half(ex, s), half(pr, s), half(c2, s), half(c1, s)))
else:                                               # fall back on the log of the running job
    for line in open("otoc_check_q3.log"):
        m = re.search(r"=== q=3 eps=([\d.]+)", line)
        if m: eps = m.group(1)
        m = re.search(r"n=(\d) M=.*projected\| for m>M/10 = ([\d.]+) ; m_1/2: exact ([\d.]+), all steps ([\d.]+), 1-step ([\d.]+)", line)
        if m:
            q3max = max(q3max or 0, float(m.group(2)))
            if int(m.group(1)) > 1:
                rows.append((3, eps, int(m.group(1)), float(m.group(3)), float(m.group(4)), None, float(m.group(5))))
body = "\n".join(r"%d & %s & %d & %.1f & %.1f & %s & %.1f\\" % (q, ("%.1f" % float(e)), n, a, b, ("%.1f" % c) if c is not None else "--", dd)
                 + ("\n\\addlinespace" if n == max(r[2] for r in rows if r[0] == q and r[1] == e) else "")
                 for (q, e, n, a, b, c, dd) in rows)
w("tab_otoc.tex", r"""\begin{table}[t]\centering\small
\begin{tabular}{@{}ccc|c|ccc@{}}
\toprule
$q$ & $\varepsilon$ & $n$ & esatto & tutti i passi \eqref{eq:walk} & 2 passi (tesi) & 1 passo (tesi)\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Valore di $m$ in cui l'OTOC attraversa $\tfrac12$ a distanza $n$ dal cono di luce:
circuito Floquet denso esatto contro la teoria proiettata risommata e le troncature della tesi.}\label{tab:otoc}
\end{table}
""" % body)
w("num_q3_maxdiff.tex", ("%.1f\\%%" % (100 * q3max)) if q3max is not None else "n.d.")

# ---------------------------------------------------------------- LCTM spectrum
rows = []
for line in open("lctm_spectrum.log"):
    m = re.match(r"\s*([\d.]+)\s+([\d.]+)\s+([\d.]+) \| ([\d.]+) \(spread.*?next \|ev\| ([\d.]+)\) \| ([\d.]+) .*? \| ([\d.]+) ", line)
    if m:
        e, z1, omz, l2, gap, l3, l4 = map(float, m.groups())
        dl = l2 - omz
        ds = "$<10^{-6}$" if abs(dl) < 1e-6 else sci(dl)
        rows.append(r"%.1f & %.6f & %.6f & %.6f & %.6f & %.6f & %s & %.3f\\" % (e, z1, omz, l2, l3, l4, ds, gap))
w("tab_spettro.tex", r"""\begin{table}[t]\centering\small
\begin{tabular}{@{}cc|c|ccc|cc@{}}
\toprule
$\varepsilon$ & $z_1$ & $1-z_1$ & $\lambda_1$ ($n=2$) & $\lambda_1$ ($n=3$) & $\lambda_1$ ($n=4$) & $\lambda_1-(1-z_1)$ & $|\lambda|$ successivo\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Autovalore subleading esatto della light-cone transfer matrix ($q=2$), media in modulo del
gruppo di $n$ autovalori quasi degeneri, e autovalore successivo.}\label{tab:spettro}
\end{table}
""" % "\n".join(rows))

# ---------------------------------------------------------------- exact structure beyond the projection
jfiles = {}
for fn in glob.glob("otoc_jordan_*_n*.json"):
    m = re.match(r"otoc_jordan_(.+)_n(\d+)\.json", fn)
    if m and int(m.group(2)) > jfiles.get(m.group(1), (0, ""))[0]:
        jfiles[m.group(1)] = (int(m.group(2)), fn)
if jfiles:
    order = ([k for k in ("eps0.2", "eps0.4", "eps0.6") if k in jfiles] + sorted(k for k in jfiles if k.startswith("haar"))
             + sorted(k for k in jfiles if k.startswith("q3")))
    def lab(k):
        if k.startswith("q3eps"):
            return r"$q=3$, $\varepsilon=%s$" % k[5:]
        if k.startswith("q3haar"):
            return r"$q=3$, Haar"
        return (r"$\varepsilon=%s$" % k[3:]) if k.startswith("eps") else ("Haar %s" % chr(ord("a") + int(k[4:])))
    rows, summ = [], {}
    for k in order:
        nmax, fn = jfiles[k]
        d = json.load(open(fn))
        al, ap = d["alpha"], d["alpha_proj"]
        tests = d["tests"]
        tmax = max(abs(a - b) / abs(a) for (_, _, a, b) in tests)
        cv = [c for n_, c in d["curves"].items() if int(n_) >= 3 and c.get("mhalf")]
        fa = max(abs(c["exact"][c["ms"].index(c["mhalf"])] - c["asym"][c["ms"].index(c["mhalf"])]) for c in cv)
        fp = max(abs(c["exact"][c["ms"].index(c["mhalf"])] - c["proj"][c["ms"].index(c["mhalf"])]) for c in cv)
        f3 = lambda x: ("%.5f" % x) if abs(x) < 0.1 else ("%.4f" % x)
        pair = lambda j: (f3(al[j]) + r"\;|\;" + f3(ap[j])) if j < len(al) else "-"
        rows.append(r"%s & %d & %.4f & %.6f & %.6f & $%s$ & $%s$ & $%s$ & %d & %s & %s & %s\\" % (
            lab(k), nmax, d["z"][0], 1 - d["z"][0], d["z2"], pair(0), pair(1), pair(2),
            len(tests), sci(tmax), sci(fa), sci(fp)))
        summ[k] = dict(nmax=nmax, tmax=tmax, fa=fa, fp=fp, al=al, ap=ap, z2=d["z2"], z1=d["z"][0], ntests=len(tests))
    w("tab_jordan.tex", r"""\begin{table}[t]\centering\footnotesize
\resizebox{\textwidth}{!}{%%
\setlength{\tabcolsep}{3.6pt}
\begin{tabular}{@{}lc|ccc|ccc|cc|cc@{}}
\toprule
 & & & & & \multicolumn{3}{c|}{rapporti dei passi $\alpha_j$: esatto $|$ proiettato} & \multicolumn{2}{c|}{test di struttura} & \multicolumn{2}{c}{errore sul fronte}\\
gate & $n_{\max}$ & $z_1$ & $1-z_1$ & $z_2$ & $j=1$ & $j=2$ & $j=3$ & n. & scarto rel. & esatto & proiettato\\
\midrule
%s
\bottomrule
\end{tabular}}
\caption{Struttura esatta oltre la proiezione, per qubit e (ultime righe) qutrit. $z_2$: autovalore subleading esatto della LCTM;
$\alpha_j=a_j/z_2$: rapporti dei passi dalla Prop.~\ref{prop:jordan}, contro $p_j/p_0$ della teoria
proiettata. «Test di struttura»: coefficienti $Q_{n,k}$, $k\ge2$, dei polinomi asintotici, predetti senza
parametri liberi. «Errore sul fronte»: massimo su $3\le n\le n_{\max}$ dello scarto dall'OTOC esatto nel
punto in cui $C=\tfrac12$.}\label{tab:jordan}
\end{table}
""" % "\n".join(rows))
    json.dump(summ, open("otoc_jordan_summary.json", "w"), indent=1)
    _a, _b = ("%.0e" % max(v["tmax"] for v in summ.values())).split("e")
    w("num_jordan_test.tex", r"%s\cdot10^{%d}" % (_a, int(_b)))

# ---------------------------------------------------------------- DU2 rank conjecture
q3 = {3: ("20/20", "$3\\cdot10^{-26}$"), 2: ("0/40", "0.45"), 4: ("0/20", "0.25"), 5: ("0/20", "0.21"), 6: ("0/20", "0.12"), 7: ("0/20", "0.11"), 8: ("0/20", "0.056")}
q4 = {}
for fn in glob.glob("du2_rank_q4_*.log"):
    for line in open(fn):
        m = re.match(r"q=4 R=(\d+) : best F = ([\d.e+-]+), #exact solutions (\d+)/(\d+)", line)
        if m:
            R = int(m.group(1)); F = float(m.group(2))
            q4[R] = ("%s/%s" % (m.group(3), m.group(4)), ("$<10^{-20}$" if F < 1e-12 else "%.3f" % F))
def rank_rows(dct, allowed):
    out = []
    for R in sorted(dct):
        out.append(r"%s%d%s & %s & %s\\" % ("\\textbf{" if R in allowed else "", R, "}" if R in allowed else "", dct[R][0], dct[R][1]))
    return "\n".join(out)
missing = [R for R in range(2, 16) if R not in q4]
w("tab_rango.tex", r"""\begin{table}[t]\centering\small
\begin{tabular}{@{}ccc@{\hspace{1.2cm}}ccc@{}}
\toprule
\multicolumn{3}{c}{$q=3$} & \multicolumn{3}{c}{$q=4$}\\
$R$ & soluzioni esatte & miglior obiettivo & $R$ & soluzioni esatte & miglior obiettivo\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Ricerca mirata di gate DU2 con spettro di Schmidt piatto di rango $R$; in grassetto i ranghi
ammessi dalla congettura. «Soluzioni esatte»: partenze che convergono a obiettivo $<10^{-14}$.%s}\label{tab:rango}
\end{table}
""" % ("\n".join("%s & %s" % (a.rstrip("\\"), b) for a, b in
                __import__("itertools").zip_longest(rank_rows(q3, {3}).split("\n"), rank_rows(q4, {2, 4, 8}).split("\n"), fillvalue=r" & & \\")).replace("\\\\ &", " &"),
       (" Per $q=4$ i ranghi %s non sono stati provati." % ", ".join(map(str, missing))) if missing else ""))
if os.path.exists("du2_q4_ergodic.json"):
    e = json.load(open("du2_q4_ergodic.json"))
    w("num_ergodico.tex", (r"per $R=2$ ($\vE=\tfrac14$) i canali di cono di luce $\cM_\pm$ sono completamente depolarizzanti e il canale "
      r"$v=0$, $\cK_R\cK$, ha autovalore subleading di modulo $%.2f$; per $R=8$ ($\vE=\tfrac34$) il canale $v=0$ è depolarizzante e "
      r"$\cM_\pm$ hanno autovalori subleading di modulo $%.2f$ e $%.2f$. In nessun canale compaiono autovalori non banali di modulo $1$: "
      r"non ci sono solitoni." "\n") % (e["2"]["M_1 = K_R K"][1], e["8"]["M_+"][1], e["8"]["M_-"][1]))

# ---------------------------------------------------------------- qubit classification
if os.path.exists("classify_q2.json"):
    c = json.load(open("classify_q2.json"))
    lab = {"FDU3": "FDU3", "DU*3": r"solo $\DUs3$", "DU3": "solo DU3"}
    rows = []
    for cond in ("FDU3", "DU*3", "DU3"):
        k = c[cond]; tot = sum(k.values())
        star = r"$^{\ast}$" if (cond == "DU3" and k["product"]) else ""
        rows.append(r"%s & %d & %d & %d & %d & %d%s & %d & \textbf{%d}\\" % (lab[cond], tot, k["DU"], k["DU2"], k["DU2 one side"],
                                                                         k["product"], star, k["diagonal class"], k["other"]))
    w("tab_classi.tex", r"""\begin{table}[!ht]\centering\small
\begin{tabular}{@{}lr|rrrrr|r@{}}
\toprule
 & & & DU2 & eq.~\eqref{eq:gate} & & diagonali, \thesis{(4.11)} & \\
condizione & partenze & DU & $(\tfrac\pi4;0,0)$ & $(\tfrac\pi4;0,1)$ & prodotti & $(J;1,1)$ & altro\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Soluzioni su due qubit trovate imponendo ciascuna condizione, classificate con gli
invarianti $(J;c_L,c_R)$ della \eqref{eq:inv}, a meno di riflessione.
$^{\ast}$Secondo valore di Schmidt $<10^{-3}$: prodotti, oppure limite $J\to0$ della linea
$(J;1,1)$, verso cui la minimizzazione converge lentamente.}\label{tab:classi}
\end{table}
""" % "\n".join(rows))

# ---------------------------------------------------------------- census
from reducibility import worldlines, elt_from_worldlines, EXAMPLES
def merged(N, D):
    rows = json.load(open("census_N%d_D%d.json" % (N, D)))
    out = {}
    for r in rows:
        if r["cls"] != "CR":
            continue
        rays = [(Fraction(v), k) for v, k in r["rays"]]
        mir = sorted((-v, k) for v, k in rays)
        key = min(tuple(rays), tuple(mir), key=lambda t: [(float(v), k) for v, k in t][::-1])
        e = out.setdefault(key, dict(count=0, example=r["example"], ng=r["ngates"], rays=tuple(rays)))
        e["count"] += r["count"]
        if r["ngates"] < e["ng"]:
            e.update(example=r["example"], ng=r["ngates"], rays=tuple(rays))
    for e in out.values():                      # the rays printed next to an example are those of that example,
        vel, _ = worldlines(e["example"], N)    # not of its mirror image
        assert tuple(elt_from_worldlines(vel, N)[0]) == e["rays"], (e["example"], e["rays"])
    return out
def E(rays, v, N):
    return sum(k * abs(Fraction(v) - vi) for vi, k in rays) / (2 * N)
nbase = {}
for fn in glob.glob("census_N*_D*.log"):
    m = re.match(r"N=(\d+) D=(\d+): (\d+) distinct", open(fn).readline())
    if m: nbase[(int(m.group(1)), int(m.group(2)))] = int(m.group(3))
summ, detail = [], []
for N, D in ((2, 5), (3, 6), (4, 5), (5, 5)):
    mg = merged(N, D)
    byn = {}
    for key in mg: byn[len(key)] = byn.get(len(key), 0) + 1
    summ.append(r"%d & $\le %d$ & %s & %d & %s\\" % (N, D, "{:,}".format(nbase.get((N, D), 0)).replace(",", r"\,"), len(mg),
                " & ".join(str(byn.get(k, 0)) if byn.get(k, 0) else "--" for k in (2, 3, 4, 5))))
    if N <= 4:
        for key in sorted(mg, key=lambda t: (len(t), [float(v) for v, k in t])):
            if len(key) < 2 or (N == 4 and len(key) < 4):
                continue
            rr = mg[key]["rays"]
            e0 = E(rr, 0, N); emin = min(E(rr, vi, N) for vi, k in rr)
            detail.append(r"%d & $\{%s\}$ & $(%s)$ & $%s$ & $%s$ & %d & \texttt{%s}\\" % (
                N, r",\,".join(frac(v) for v, k in rr), ",".join(str(k) for v, k in rr), frac(e0), frac(emin), mg[key]["count"],
                str(mg[key]["example"]).replace(" ", "")))
w("tab_censimento.tex", r"""\begin{table}[t]\centering\small
\begin{tabular}{@{}ccrc|cccc@{}}
\toprule
 & & & strutture di raggi & \multicolumn{4}{c}{per numero di raggi}\\
$N$ & profondità & base gate & compl.\ riducibili & 2 & 3 & 4 & 5\\
\midrule
%s
\bottomrule
\end{tabular}

\vspace{6pt}
\renewcommand{\arraystretch}{1.25}
\begin{tabular}{@{}clcccrl@{}}
\toprule
$N$ & velocità $v_i$ & molteplicità & $\cE(0)$ & $\min_v\cE$ & \# & esempio (strati dal basso)\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Sopra: censimento dei base gate (a meno di riflessione); le strutture di raggi sono contate a
meno di specchio; il totale include quella banale con sole worldline ferme. Sotto: tutte le strutture
completamente riducibili per $N\le3$ e quelle a quattro raggi per $N=4$, con la line tension
\eqref{eq:elt629} in $v=0$ e al minimo.}\label{tab:cens}
\end{table}
""" % ("\n".join(summ), "\n".join(detail)))

# ---------------------------------------------------------------- quench scan
lat = dict(EXAMPLES)
lat.update({'sheared (C.11)': (2, [[1], [0]]), '3-ray asym. {-1,0,1/3}': (3, [[0, 2], [1], [0]]),
            '3-ray asym. {-1,-1/3,1}': (3, [[0, 2], [1, 3], [0, 2, 4]]), '4-ray asym.': (4, [[0, 2, 4, 6], [1, 3], [2, 4], [1, 3, 5]])})
nice = {'DU brickwork (6.3)': r"brickwork DU \thesis{(6.3)}", 'Kagome (6.4)': r"Kagome \thesis{(6.4)}", '3-pyramid (6.12)': r"3-pyramid \thesis{(6.12)}",
        'unsolvable (6.14)': r"\thesis{(6.14)}", '4-pyramid (6.5)': r"4-pyramid \thesis{(6.5)}", '4-rocket (6.9)': r"4-rocket \thesis{(6.9)}",
        '5-ray (6.10)': r"5-ray \thesis{(6.10)}", 'sheared (C.11)': r"inclinato \thesis{(C.11)}", '3-ray asym. {-1,0,1/3}': "3 raggi asimm.",
        '3-ray asym. {-1,-1/3,1}': "3 raggi asimm.", '4-ray asym.': "4 raggi asimm."}
res = []
for fn in sorted(glob.glob("quench_scan_*.json")):
    res += json.load(open(fn))
seen, rows = set(), []
for r in sorted(res, key=lambda r: (r["N"], r["name"])):
    if r["name"] in seen:
        continue
    seen.add(r["name"])
    N, layers = lat[r["name"]]
    vel, _ = worldlines(layers, N); rays, vE = elt_from_worldlines(vel, N)
    emin = min(E(rays, vi, N) for vi, k in rays)
    rate = ", ".join("$%s$" % frac(k) for k in sorted(r["rates"], key=Fraction)) if r["rates"] else "--"
    rows.append(r"%s & %d & $\{%s\}$ & $%s$ & $%s$ & %d/%d & %s\\" % (nice[r["name"]], N, r",\,".join(frac(v) for v, k in rays), frac(vE), frac(emin),
                                                                 r["nsolv"], r["ntot"], rate))
w("tab_quench.tex", r"""\begin{table}[t]\centering\small
\renewcommand{\arraystretch}{1.25}
\begin{tabular}{@{}lclccrc@{}}
\toprule
reticolo & $N$ & raggi & $\cE(0)$ & $\min_v\cE$ & risolubili & velocità esatta\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Quench da stati prodotto di coppie di Bell. «Risolubili»: accoppiamenti di periodo $2N$ per cui
il diagramma è completamente riducibile a ogni tempo provato, sul totale. La velocità è il tasso di
crescita di $S_A$ per taglio e per strato in unità di $N\ln d$.}\label{tab:quench}
\end{table}
""" % "\n".join(rows))

# ---------------------------------------------------------------- disordered Hayden-Preskill
if os.path.exists("hp_disorder.json"):
    d = json.load(open("hp_disorder.json")); rows = []
    for L in (32, 64, 128, 256, 512):
        a, b = d["1_%d" % L], d["3_%d" % L]
        f = lambda x: sci(x).strip("$")
        rows.append(r"%d & $%s$ & $%s$ & %.3f & $%s$ & $%s$ & %.3f\\" % (L, f(a["Pinf_typ"]), f(a["Pinf_mean"]), a["delta_inf"],
                                                                      f(b["Pinf_typ"]), f(b["Pinf_mean"]), b["delta_inf"]))
    w("tab_hpdis.tex", r"""\begin{table}[t]\centering\small
\begin{tabular}{@{}c|ccc|ccc@{}}
\toprule
 & \multicolumn{3}{c|}{$\Delta=1$} & \multicolumn{3}{c}{$\Delta=3$}\\
$L$ & $P_D^{\rm typ}$ & $\langle P_D\rangle$ & $\langle\delta_\infty\rangle$ & $P_D^{\rm typ}$ & $\langle P_D\rangle$ & $\langle\delta_\infty\rangle$\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Trasmissione a tempo infinito dal sito $1$ alla metà destra della catena a hopping casuale e
errore di decodifica medio ($L_A=1$), per accoppiamenti $J_i=u_i^{\Delta}$. Tipico: $\exp\langle\ln P_D\rangle$.}\label{tab:hpdis}
\end{table}
""" % "\n".join(rows))

# ---------------------------------------------------------------- anticoncentration / magic
fams = [("haar", "Haar"), ("du", "DU"), ("du2", "DU2 (Kagome)"), ("sheared", "FDU3 (KIM inclinato)"), ("czgen", "classe CZ generica")]
Ls = [L for L in (8, 10, 12, 16) if os.path.exists("magic_ac_L%d.json" % L)]
def last_above(y, thr):
    idx = np.where(np.asarray(y) > thr)[0]
    return int(idx[-1]) + 1 if len(idx) else 0
rows = []
for k, lab in fams:
    cells = []
    for L in Ls:
        m = np.array(json.load(open("magic_ac_L%d.json" % L))[k]["mean"]); T = len(m) - 1
        t1 = last_above(np.abs(m[:, 0] - 2), 0.2)
        cells.append(("%d" % t1) if t1 <= T - 1 else ("$>%d$" % T))
    for L in Ls:
        if L > 12:
            continue
        m = np.array(json.load(open("magic_ac_L%d.json" % L))[k]["mean"]); T = len(m) - 1
        t2 = last_above(np.log2(2 ** L + 3) - 2 - m[:, 1], 0.1)
        cells.append(("%d" % t2) if t2 <= T - 1 else ("$>%d$" % T))
    rows.append("%s & %s\\\\" % (lab, " & ".join(cells)))
nm = len([L for L in Ls if L <= 12])
w("tab_magia.tex", r"""\begin{table}[t]\centering\small
\begin{tabular}{@{}l|%s|%s@{}}
\toprule
 & \multicolumn{%d}{c|}{$t$: $|2^L\sum p^2-2|<0.2$} & \multicolumn{%d}{c}{$t$: $M_2^{\rm Haar}-M_2<0.1$}\\
famiglia & %s & %s\\
\midrule
%s
\bottomrule
\end{tabular}
\caption{Numero di strati dopo il quale la probabilità di collisione media resta entro $0.2$ dal valore
di Porter--Thomas e il deficit medio di entropia stabilizzatrice resta sotto $0.1$.}\label{tab:magia}
\end{table}
""" % ("c" * len(Ls), "c" * nm, len(Ls), nm, " & ".join("$L=%d$" % L for L in Ls), " & ".join("$L=%d$" % L for L in Ls if L <= 12), "\n".join(rows)))
print("tables written:", sorted(os.listdir(OUT)))
