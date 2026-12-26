"""Figures of the tensile experiment and the thermal ring -> report/figures   (after 11_experiment/compare.py)"""
import os, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.colors import LinearSegmentedColormap
R = os.path.realpath(os.path.dirname(os.path.abspath(__file__)) + "/.."); V = os.path.realpath(R + "/../validation"); sys.path[:0] = [V + "/10_thermal_ring", V + "/common"]
from raw import read
C = ["#257de0", "#f47230", "#00a07f"]; MUT = "#666666"
SEQ = LinearSegmentedColormap.from_list("seq", ["#eef4fc", "#9cc5f3", "#257de0", "#0b2e59"]); DIV = LinearSegmentedColormap.from_list("div", ["#0b3c7d", "#257de0", "#a9cdf5", "#f1f1f1", "#f9bf9f", "#f47230", "#8a2f05"])
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUT, "xtick.color": MUT, "ytick.color": MUT,
    "axes.grid": True, "grid.color": "#e8e8e8", "grid.linewidth": .6, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 8, "axes.titlesize": 9, "lines.linewidth": 1.8, "pdf.fonttype": 42})
def field(f, ax, x, y, q, lim, cm, title, lev=21, hole=4.3):
    t = mtri.Triangulation(x, y); e = np.hypot(x[t.triangles].mean(1), y[t.triangles].mean(1)); t.set_mask(e < hole)
    m = ax.tricontourf(t, np.clip(q, *lim), levels=np.linspace(*lim, lev), cmap=cm); ax.set_aspect("equal"); ax.grid(False); ax.set_title(title, loc="left"); ax.set_xticks(range(-40, 41, 20)); ax.set_yticks([-10, 0, 10])
    b = f.colorbar(m, ax=ax, pad=.015, aspect=9, ticks=np.linspace(*lim, 5)); b.outline.set_visible(False); b.ax.tick_params(labelsize=7)
def disp():
    P = np.load(V + "/11_experiment/points.npz"); x, y = P["x"], P["y"]; f, ax = plt.subplots(6, 1, figsize=(6.6, 8.6), constrained_layout=True, sharex=True)
    for i, (m, c, n, l, d, cm) in enumerate(((P["um"], P["U"], "u", 24, 3, DIV), (P["vm"], P["V"], "v", 5, 2, DIV))):
        field(f, ax[3*i], x, y, m, (-l, l), cm, f"${n}$ measured [$\\mu$m]"); field(f, ax[3*i+1], x, y, c, (-l, l), cm, f"${n}$ computed [$\\mu$m]"); field(f, ax[3*i+2], x, y, m-c, (-d, d), cm, f"${n}$ measured $-$ computed [$\\mu$m]")
    ax[-1].set_xlabel("$x$ [mm]"); f.savefig(R + "/figures/experiment_disp.png", bbox_inches="tight", dpi=250); plt.close(f)
def prof():
    P = np.load(V + "/11_experiment/points.npz"); x, y, Sm, Sc = P["x"], P["y"], P["Sm"], P["Sc"]; f, ax = plt.subplots(1, 3, figsize=(6.8, 2.6), constrained_layout=True)
    k = abs(y) < 9; o = np.argsort(x[k]); a = ax[0]; a.plot(x[k], P["um"][k], ".", ms=1.6, color=C[1], alpha=.5, label="measured"); k = (abs(y) > 6) & (abs(y) < 7); o = np.argsort(x[k]); a.plot(x[k][o], P["U"][k][o], color=C[0], lw=1.2, label="computed, $6<|y|<7$"); a.set_xlabel("$x$ [mm]"); a.set_title("(a) $u$ [$\\mu$m]"); a.legend(markerscale=4, loc="lower right", fontsize=7, handlelength=1.2)
    a = ax[1]; X = np.arange(-37.5, 38, 3)
    for S, s, c, l in ((Sm, "o", C[1], "measured"), (Sc, "-", C[0], "computed")):
        q = [np.nanmedian(S[(abs(x-t) < 1.5) & (abs(y) > 5) & (abs(y) < 8), 0]) for t in X]; a.plot(X, q, s, color=c, ms=4, mec="white", mew=.5, label=l)
    a.set_xlabel("$x$ [mm]"); a.set_title("(b) $\\varepsilon_{xx}$ [$10^{-6}$], $5<|y|<8$ mm"); a.set_ylim(0, 1000); a.legend(loc="lower center")
    a = ax[2]; k = (abs(x) < 1.) & np.isfinite(Sm[:, 0]); a.plot(y[k], Sm[k, 0], "o", ms=4, color=C[1], mec="white", mew=.5, label="measured"); o = np.argsort(y[k]); a.plot(y[k], Sc[k, 0], "s", ms=3.5, color=C[0], mec="white", mew=.4, label="computed"); a.axvspan(-4, 4, color="#eeeeee"); a.set_xlabel("$y$ [mm]"); a.set_title("(c) $\\varepsilon_{xx}$ [$10^{-6}$], $|x|<1$ mm"); a.set_ylim(0, 1400); a.legend(loc="lower center", fontsize=7)
    f.savefig(R + "/figures/experiment_profiles.pdf", bbox_inches="tight"); plt.close(f)
def stress(level):
    F = read(f"{V}/11_experiment/runs/{level}", "Face"); f, ax = plt.subplots(2, 1, figsize=(6.6, 2.9), constrained_layout=True)
    for a, z, t in zip(ax, (F[:, 2].min(), F[:, 2].max()), ("mid-plane", "front face")):
        k = abs(F[:, 2]-z) < 1e-9; field(f, a, 1e3*F[k, 0], 1e3*F[k, 1], F[k, 7]/106.26e6, (0, 3.6), SEQ, "$\\sigma_{xx}/\\sigma_0$, " + t, 25, 4.); a.set_xticks(range(0, 61, 10)); a.set_yticks([0, 5, 10, 15])
        X = np.linspace(45, 60, 40); a.fill_between(X, 10.025+25-np.sqrt(625-(X-45)**2), 16, color="white", zorder=3); a.fill_between([0, 45], 10.025, 16, color="white", zorder=3); a.set_ylim(0, 15.1)
    ax[1].set_xlabel("$x$ [mm]"); f.savefig(R + "/figures/experiment_stress.png", bbox_inches="tight", dpi=250); plt.close(f)
def thermal():
    from analyse import exact, S0
    f, ax = plt.subplots(1, 3, figsize=(6.8, 2.5), constrained_layout=True); r = np.linspace(1, 2, 200); e = exact(r)
    A = read(V + "/10_thermal_ring/runs/L5", "Cell"); F = read(V + "/10_thermal_ring/runs/L5", "Face"); F = F[abs(F[:, 2]-A[0, 2]) < 1e-6]; Z = np.vstack((A, F)); c, s = (Z[:, i]/np.hypot(Z[:, 0], Z[:, 1]) for i in (0, 1)); st = (Z[:, 7]*s*s+Z[:, 8]*c*c-2*Z[:, 10]*s*c)/S0
    t = mtri.Triangulation(Z[:, 0], Z[:, 1]); t.set_mask(np.hypot(Z[:, 0][t.triangles].mean(1), Z[:, 1][t.triangles].mean(1)) < 1)
    m = ax[0].tricontourf(t, st, levels=np.linspace(-1.25, 1.25, 21), cmap=DIV); ax[0].set_aspect("equal"); ax[0].grid(False); ax[0].set_title("(a) $\\sigma_{\\theta\\theta}/\\sigma_T$"); b = f.colorbar(m, ax=ax[0], shrink=.8, ticks=[-1, -.5, 0, .5, 1]); b.outline.set_visible(False)
    B = read(V + "/10_thermal_ring/runs/L2", "Cell"); q = np.hypot(B[:, 0], B[:, 1]); c, s = B[:, 0]/q, B[:, 1]/q; sr, sh = (B[:, 7]*c*c+B[:, 8]*s*s+2*B[:, 10]*s*c)/S0, (B[:, 7]*s*s+B[:, 8]*c*c-2*B[:, 10]*s*c)/S0
    for v, w, k, l in ((e[1], sr, 1, "$\\sigma_{rr}$"), (e[2], sh, 0, "$\\sigma_{\\theta\\theta}$"), (e[3], B[:, 9]/S0, 2, "$\\sigma_{zz}$")): ax[1].plot(r, v/S0, color=C[k], label=l); ax[1].plot(q, w, "o", ms=3, color=C[k], mec="white", mew=.4)
    ax[1].set_xlabel("$r/a$"); ax[1].set_title("(b) stresses$/\\sigma_T$"); ax[1].legend()
    import csv; D = list(csv.DictReader(open(V + "/10_thermal_ring/results.csv"))); n = [8*2**i for i in range(len(D))]
    for k, l, c in (("ur", "$u_r$", 0), ("e_sa", "$\\sigma_{\\theta\\theta}(a)$", 2), ("sth_int", "$\\sigma_{\\theta\\theta}$, interior", 1)): ax[2].loglog(n, [float(q[k]) for q in D], "o-", ms=4, color=C[c], mec="white", mew=.5, label=l)
    ax[2].loglog(n, [.12*(8/q)**2 for q in n], "--", color=MUT, lw=1); ax[2].annotate("$h^2$", (n[1], .012), color=MUT, fontsize=8); ax[2].set_xticks(n); ax[2].set_xticklabels(n); ax[2].minorticks_off(); ax[2].set_xlabel("radial cells"); ax[2].set_title("(c) error [%]"); ax[2].legend(fontsize=7)
    f.savefig(R + "/figures/thermal_ring.png", bbox_inches="tight", dpi=250); plt.close(f)
if __name__ == "__main__": disp(); prof(); stress(sys.argv[1] if len(sys.argv) > 1 else "L4"); thermal()
