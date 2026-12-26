"""Figures of the journal -> journal/figures   (python3 journal/figures.py)"""
import os, re, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
J = os.path.dirname(os.path.realpath(__file__)); R = J + "/../validation/5_convergence/runs"; INK, MUT = "#191919", "#666666"
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUT, "xtick.color": MUT, "ytick.color": MUT,
    "axes.grid": True, "grid.color": "#e8e8e8", "grid.linewidth": .6, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.8, "pdf.fonttype": 42})
# residual histories, cantilever L1; depth is ordered: one hue, light to dark
f, a = plt.subplots(figsize=(5.6, 3))
for m, c in ((0, "#9cc5f3"), (2, "#5fa3ec"), (5, "#257de0"), (20, "#0b2e59")):
    d = np.array([[float(v) for v in l.split()[:3]] for l in open(f"{R}/cant_L1_m{m}/log") if re.match(r"\d+\t", l)])[1:]
    a.loglog(d[:, 0], d[:, 1:].max(1), color=c, label=f"$m={m}$" + (" (no acceleration)" if m == 0 else ""))
a.set_xlabel("outer iteration"); a.set_ylabel("residual"); a.legend(); f.savefig(J + "/figures/anderson.pdf", bbox_inches="tight"); plt.close(f)
# sigma_theta on the hole edge of hole.vog (16 faces), printed by a debug build on 25 December:
# theta, value extrapolated to the face, r of the cell centre, value in the cell
D = np.array("""2.8 -0.743 1.0209 -0.819  8.4 -0.762 1.0138 -0.777  14.1 -0.823 1.0230 -0.710  19.7 -0.146 1.0170 -0.296  25.3 -0.568 1.0169 -0.359  30.9 0.322 1.0226 0.223
36.6 0.343 1.0246 0.413  42.2 0.959 1.0167 0.868  47.8 1.034 1.0196 1.115  53.4 1.286 1.0189 1.431  59.1 1.512 1.0202 1.721  64.7 1.694 1.0241 1.968
70.3 2.261 1.0235 2.338  75.9 2.284 1.0211 2.481  81.6 2.260 1.0261 2.587  87.2 2.473 1.0234 2.671""".split(), float).reshape(-1, 4)
t = np.linspace(0, 90, 200); k = lambda r, q: .5*(1+1/r**2) - .5*(1+3/r**4)*np.cos(2*np.radians(q))
f, a = plt.subplots(figsize=(5.6, 3)); a.plot(t, k(1, t), color=INK, lw=1.3, label="Kirsch, at the edge"); a.plot(t, k(1.021, t), color=MUT, lw=1, ls="--", label="Kirsch, at the cell centres ($r=1.021a$)")
a.plot(D[:, 0], D[:, 3], "o", color="#257de0", ms=5, label="computed, cell"); a.plot(D[:, 0], D[:, 1], "s", color="#f47230", ms=5, label="extrapolated to the face")
a.set_xlabel(r"$\theta$ (degrees)"); a.set_ylabel(r"$\sigma_\theta/\sigma_\infty$"); a.legend(); f.savefig(J + "/figures/hole_edge.pdf", bbox_inches="tight")
