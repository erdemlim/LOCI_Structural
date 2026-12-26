"""All result figures of the report -> report/figures   (python3 report/scripts/figures.py)"""
import os, re, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import NullFormatter, MaxNLocator
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.realpath(HERE + "/.."); V = os.path.realpath(R + "/../validation"); sys.path.insert(0, V + "/common")
import csv
import analyse as A
from analyse import load, kirsch, lame, P, NU, E, MU, Field
C = ["#257de0", "#f47230", "#00a07f"]; INK, MUT = "#191919", "#666666"
SEQ = LinearSegmentedColormap.from_list("seq", ["#eef4fc", "#9cc5f3", "#257de0", "#0b2e59"]); DIV = LinearSegmentedColormap.from_list("div", ["#0b3c7d", "#257de0", "#a9cdf5", "#f1f1f1", "#f9bf9f", "#f47230", "#8a2f05"])
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUT, "xtick.color": MUT, "ytick.color": MUT,
    "axes.grid": True, "grid.color": "#e8e8e8", "grid.linewidth": .6, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 8, "axes.titlesize": 10, "lines.linewidth": 1.8, "pdf.fonttype": 42})
def done(f, n, ext="pdf"): f.savefig(f"{R}/figures/{n}.{ext}", bbox_inches="tight", dpi=300); plt.close(f)
def table(c): return [{k: (float(v) if re.match(r"^-?[\d.]+(e-?\d+)?$", v) else v) for k, v in r.items()} for r in csv.DictReader(open(f"{V}/{c}/results.csv"))]
def cloud(case, lv, hole=0.):
    c, f, _ = load(case, lv); x, y = np.r_[c.x, f.x], np.r_[c.y, f.y]; return c, f, x, y
def contour(ax, x, y, v, title, signed=None, hole=0., n=15, unit="", vlim=None, box=None):
    k = np.ones(len(x), bool) if box is None else (x < box*1.15) & (y < box*1.15); x, y, v = x[k], y[k], v[k]
    t = mtri.Triangulation(x, y); 
    if hole:
        xm, ym = x[t.triangles].mean(1), y[t.triangles].mean(1); e = np.hypot(x, y)[t.triangles]; t.set_mask((np.hypot(xm, ym) < hole) | ((e < hole*1.0001).all(1)))
    s = v if box is None else v[(x < box) & (y < box)]; lo, hi = vlim or (s.min(), s.max()); signed = (lo < -.05*hi) if signed is None else signed
    if signed: m = max(-lo, hi); norm = plt.Normalize(-m, m)
    else: norm = plt.Normalize(lo, hi)
    lev = MaxNLocator(n).tick_values(lo, hi); q = ax.tricontourf(t, v, levels=lev, cmap=DIV if signed else SEQ, norm=norm, extend="both" if vlim else "neither"); ax.tricontour(t, v, levels=lev, colors="k", linewidths=.2, alpha=.35)
    ax.set_aspect("equal"); ax.grid(False); ax.set_title(title); ax.set_xticks(ax.get_xticks()); b = ax.figure.colorbar(q, ax=ax, shrink=.85, pad=.02, aspect=18); b.ax.tick_params(labelsize=7); b.outline.set_visible(False); b.locator = MaxNLocator(6); b.update_ticks()
    if box: ax.set_xlim(0, box); ax.set_ylim(0, box)
    else: ax.set_xlim(x.min(), x.max()); ax.set_ylim(y.min(), y.max())
def hexes(path):
    import struct; from vtu import read
    raw = open(path, "rb").read(); base = raw.find(b"_", raw.find(b"<AppendedData encoding='raw'>")) + 1
    tag = next(m for m in re.findall(rb"<DataArray[^>]*>", raw) if b"Name='connectivity'" in m); b = base + int(re.search(rb"offset='(\d+)'", tag)[1])
    return read(path)["Position"], np.frombuffer(raw[b+4:b+4+struct.unpack("<I", raw[b:b+4])[0]], "<i4").reshape(-1, 8)
def drawmesh(ax, c, l, box=None, lw=.4, col=C[0]):
    co, q = hexes(f"{V}/{c}/runs/{l}/fields.vtu"); poly = []
    for h in q:
        p = co[h[np.argsort(co[h, 2])[:4]], :2]; m = p.mean(0); poly.append(p[np.argsort(np.arctan2(*(p-m).T[::-1]))])
    from matplotlib.collections import PolyCollection
    ax.add_collection(PolyCollection(poly, fc="none", ec=col, lw=lw)); ax.set_aspect("equal"); ax.grid(False); a = np.vstack(poly); ax.set_xlim(0, box or a[:, 0].max()); ax.set_ylim(0, box or a[:, 1].max())
def meshes():
    f = plt.figure(figsize=(6.6, 5.6)); g = f.add_gridspec(3, 2, height_ratios=[1, 1, 4.6], hspace=.35)
    for s, c, l, t, b in ((g[0, 0], "1_uniaxial", "L2", "(a) bar, regular (L2)", None), (g[0, 1], "1_uniaxial", "D2", "(b) bar, distorted (D2)", None), (g[1, :], "2_cantilever", "L2", "(c) cantilever (L2)", None), (g[2, 0], "3_plate_hole", "W40_L2", "(d) plate with hole, near the hole (W40_L2)", 3), (g[2, 1], "4_lame_ring", "L2", "(e) ring (L2)", None)):
        a = f.add_subplot(s); drawmesh(a, c, l, b); a.set_title(t, fontsize=9)
    done(f, "meshes")
def uniaxial():
    c, f, x, y = cloud("1_uniaxial", "D3"); g, ax = plt.subplots(2, 1, figsize=(6.2, 3.2), constrained_layout=True)
    for a, k, t in zip(ax, ("u", "v"), (r"$u$ [$\mu$m]", r"$v$ [$\mu$m]")): contour(a, x, y, 1e6*np.r_[getattr(c, k), getattr(f, k)], t, n=12); drawmesh(a, "1_uniaxial", "D3", lw=.15, col="#555555")
    done(g, "uniaxial_contour", "png")
def cantilever():
    c, f, x, y = cloud("2_cantilever", "L5"); g, ax = plt.subplots(5, 1, figsize=(6.2, 8.2), constrained_layout=True); v = lambda k: np.r_[getattr(c, k), getattr(f, k)]
    contour(ax[0], x, y, 1e3*v("v"), r"$v$ [mm]"); contour(ax[1], x, y, 1e6*v("u"), r"$u$ [$\mu$m]")
    contour(ax[2], x, y, v("X")/1e6, r"$\sigma_{xx}$ [MPa]", vlim=(-28, 28)); contour(ax[3], x, y, v("T")/1e6, r"$\sigma_{xy}$ [MPa]", vlim=(-.5, 2), signed=False, n=12); contour(ax[4], x, y, v("vm")/1e6, r"$\sigma_{vM}$ [MPa]", vlim=(0, 26))
    done(g, "cantilever_contour", "png")
    s = 200; g, a = plt.subplots(figsize=(6.2, 2.2)); X, Y = x+s*v("u"), y+s*v("v"); t = mtri.Triangulation(x, y); q = a.tripcolor(mtri.Triangulation(X, Y, t.triangles), np.hypot(v("u"), v("v"))*1e3, cmap=SEQ, shading="gouraud")
    a.plot([0, 1, 1, 0, 0], [0, 0, .2, .2, 0], "--", color=MUT, lw=1); a.set_aspect("equal"); a.grid(False); b = g.colorbar(q, ax=a, shrink=.9, pad=.02); b.outline.set_visible(False); a.set_title(r"$|\mathbf{w}|$ [mm], displacement $\times 200$"); done(g, "cantilever_deformed", "png")
    r = table("2_cantilever"); g, ax = plt.subplots(1, 3, figsize=(6.8, 2.5), constrained_layout=True); a = ax[0]
    n = [q["ny"] for q in r]; a.plot(n, [q["tip_timo"] for q in r], "o-", color=C[0], ms=4.5); a.axhline(.99319, color=INK, lw=.9, ls="--"); a.text(4, .988, "Q9 FEM 0.9932", va="top", fontsize=7.5); a.set_xscale("log", base=2); a.set_xticks(n, [str(int(i)) for i in n]); a.set_xlabel("cells through depth"); a.set_title("(a) tip deflection / Timoshenko", fontsize=9)
    H = .2; sig = P*H*.5*(H/2)/(H**3/12)
    for i, k in zip((1, 3, 5), C):
        cc, ff, _ = load("2_cantilever", f"L{i}"); h = 1/(10*2**i); m = abs(cc.x-.5) < .6*h; ys = np.unique(cc.y[m].round(7)); av = lambda q: np.array([q[m & (abs(cc.y-z) < 1e-6)].mean() for z in ys])
        ax[1].plot(av(cc.X)/1e6, ys/H, "o-", ms=2.5 if i < 5 else 0, color=k, lw=1.3, label=f"L{i}"); ax[2].plot(av(cc.T)/1e6, ys/H, "o-", ms=2.5 if i < 5 else 0, color=k, lw=1.3, label=f"L{i}")
    ys = np.linspace(0, 1, 50); ax[1].plot(sig*(1-2*ys)/1e6, ys, "--", color=INK, lw=.9, label="beam theory"); ax[2].plot(6*ys*(1-ys), ys, "--", color=INK, lw=.9)
    ax[1].set_title(r"(b) $\sigma_{xx}$, $x=L/2$ [MPa]", fontsize=9); ax[2].set_title(r"(c) $\sigma_{xy}$, $x=L/2$ [MPa]", fontsize=9); ax[1].set_ylabel("$y/H$"); ax[1].legend(fontsize=7); done(g, "cantilever")
def hole():
    c, f, x, y = cloud("3_plate_hole", "W40_L4"); v = lambda k: np.r_[getattr(c, k), getattr(f, k)]; g, ax = plt.subplots(2, 2, figsize=(6.6, 5.6), constrained_layout=True)
    for a, k, t in zip(ax.flat, ("X", "Y", "T", "vm"), (r"$\sigma_{xx}/\sigma_\infty$", r"$\sigma_{yy}/\sigma_\infty$", r"$\sigma_{xy}/\sigma_\infty$", r"$\sigma_{vM}/\sigma_\infty$")): contour(a, x, y, v(k)/P, t, hole=1., box=4., n=16)
    done(g, "hole_contour", "png")
    g, ax = plt.subplots(1, 3, figsize=(7., 2.5), constrained_layout=True); st = v("st")/P; r, t = np.hypot(x, y), np.arctan2(y, x); ex = kirsch(np.maximum(r, 1.), t)[1]
    contour(ax[0], x, y, st, r"(a) $\sigma_{\theta\theta}/\sigma_\infty$, FVM", hole=1., box=3., n=12); contour(ax[1], x, y, ex, "(b) Kirsch", hole=1., box=3., n=12); contour(ax[2], x, y, 100*(st-ex), r"(c) difference [% $\sigma_\infty$]", hole=1., box=3., n=10); done(g, "hole_exact", "png")
    g, ax = plt.subplots(1, 2, figsize=(6.2, 2.9), constrained_layout=True); contour(ax[0], x, y, 1e6*v("u"), r"$u$ [$\mu$m]", hole=1., box=4.); contour(ax[1], x, y, 1e6*v("v"), r"$v$ [$\mu$m]", hole=1., box=4.); done(g, "hole_disp", "png")
    r = table("3_plate_hole"); g, ax = plt.subplots(1, 3, figsize=(7., 2.7), constrained_layout=True); a = ax[0]
    for W, k, ref in ((10, C[1], 3.0858), (40, C[0], 3.0051)):
        q = [z for z in r if z["mesh"].startswith(f"W{W}_")]; a.plot([z["nhole"] for z in q], [z["Kt"] for z in q], "o-", color=k, ms=4.5, label=f"$W={W}a$"); a.axhline(ref, color=k, lw=.9, ls="--")
    a.set_xscale("log", base=2); a.set_xticks([24, 48, 96, 192], ["24", "48", "96", "192"]); a.xaxis.set_minor_formatter(NullFormatter()); a.set_xlabel("faces on quarter hole"); a.set_title("(a) $K_t$", fontsize=9); a.legend(loc="center right", fontsize=7.5)
    th = np.linspace(0, np.pi/2, 181); from scipy.interpolate import CloughTocher2DInterpolator as CT
    for i, k in zip((1, 2, 4), C):
        cc, ff, _ = load("3_plate_hole", f"W40_L{i}"); h = ff.r < 1.0001; o = np.argsort(ff.th[h]); ax[1].plot(ff.th[h][o], ff.st[h][o]/P, "o" if i < 3 else "-", ms=3, color=k, label=f"L{i}", lw=1.3)
        X, Y, T = np.r_[cc.x, ff.x], np.r_[cc.y, ff.y], np.r_[cc.T, ff.T]; m = X*X+Y*Y < 9; ax[2].plot(np.degrees(th[2:-2]), CT(np.c_[np.log(np.hypot(X, Y)), np.arctan2(Y, X)][m], T[m])(np.full(len(th), np.log(1.25)), th)[2:-2]/P, color=k, label=f"L{i}", lw=1.3)
    sr, s, q = kirsch(1.25, th); ax[1].plot(np.degrees(th), 1-2*np.cos(2*th), "--", color=INK, lw=.9, label="Kirsch"); ax[2].plot(np.degrees(th), (sr-s)*np.sin(th)*np.cos(th)+q*np.cos(2*th), "--", color=INK, lw=.9)
    ax[1].set_title(r"(b) $\sigma_{\theta\theta}/\sigma_\infty$, $r=a$", fontsize=9); ax[2].set_title(r"(c) $\sigma_{xy}/\sigma_\infty$, $r=1.25a$", fontsize=9); ax[1].legend(fontsize=7)
    for a in ax[1:]: a.set_xlabel(r"$\theta$ [°]"); a.set_xticks([0, 30, 60, 90])
    done(g, "hole")
def sxy125():
    from scipy.interpolate import CloughTocher2DInterpolator as CT; th = np.radians(np.arange(1, 90)); sr, s, q = kirsch(1.25, th); ex = (sr-s)*np.sin(th)*np.cos(th)+q*np.cos(2*th)
    for i in range(1, 5):
        cc, ff, _ = load("3_plate_hole", f"W40_L{i}"); X, Y, T = np.r_[cc.x, ff.x], np.r_[cc.y, ff.y], np.r_[cc.T, ff.T]; m = X*X+Y*Y < 9
        d = CT(np.c_[np.log(np.hypot(X, Y)), np.arctan2(Y, X)][m], T[m])(np.full(len(th), np.log(1.25)), th)/P-ex; print("W40_L%d sxy(r=1.25a) max err %.3f%% of peak" % (i, 100*np.nanmax(abs(d))/abs(ex).max()))
def ring():
    c, f, x, y = cloud("4_lame_ring", "L5"); v = lambda k: np.r_[getattr(c, k), getattr(f, k)]; g, ax = plt.subplots(2, 2, figsize=(6.4, 5.4), constrained_layout=True)
    for a, k, t, s in zip(ax.flat, ("ur", "sr", "st", "vm"), (r"$u_r$ [$\mu$m]", r"$\sigma_{rr}/p$", r"$\sigma_{\theta\theta}/p$", r"$\sigma_{vM}/p$"), (1e6, 1/P, 1/P, 1/P)): contour(a, x, y, s*v(k), t, hole=1.)
    done(g, "ring_contour", "png")
    r = table("4_lame_ring"); g, ax = plt.subplots(1, 3, figsize=(7., 2.8), constrained_layout=True); n = np.array([q["nr"] for q in r]); a = ax[0]
    for k, l, m in (("ur_l2_pct", r"$u_r$", C[0]), ("sth_int_pct", r"$\sigma_{\theta\theta}$, interior", C[1]), ("sth_a_err_pct", r"$\sigma_{\theta\theta}$, $r=a$", C[2])): a.loglog(n, [q[k] for q in r], "o-", color=m, ms=4, label=l, lw=1.4)
    a.loglog(n, .55*(8/n)**2, "--", color=MUT, lw=.9); a.text(40, .009, "$h^2$", fontsize=8, color=MUT); a.set_ylim(3e-4, 8); a.set_title("(a) error [%]", fontsize=9); a.legend(fontsize=7, loc="lower left")
    L = open(V + "/7_ablation/ring_edge.txt").read(); a = ax[1]
    for m, l, k in ((0, "cell gradient copied", C[1]), (1, "extrapolated to face", C[0])):
        z = [float(q.split("[")[1].split()[3]) for q in re.findall(rf"(?m)^{m} L.*", L)]; a.loglog([8, 16, 32, 64], z, "o-", color=k, ms=4, label=l, lw=1.4)
    a.loglog([8, 64], [32, 4], ":", color=MUT, lw=.9); a.loglog([8, 64], [5.5, 5.5/64], "--", color=MUT, lw=.9); a.set_title(r"(b) $\sigma_{\theta\theta}(a)$ error [% of $p$]", fontsize=9); a.set_ylim(8e-3, 40); a.legend(fontsize=7, loc="lower left")
    for a in ax[:2]: a.set_xticks(n if a is ax[0] else n[:4], [str(int(k)) for k in (n if a is ax[0] else n[:4])]); a.xaxis.set_minor_formatter(NullFormatter()); a.set_xlabel("radial cells")
    a = ax[2]; rr = np.linspace(1, 2, 100)
    for i, k in ((1, C[1]), (5, C[0])):
        cc, _, _ = load("4_lame_ring", f"L{i}"); m = cc.th < 45/(3*2**i); o = np.argsort(cc.r[m]); [a.plot(cc.r[m][o], z[m][o]/P, "o" if i == 1 else "-", ms=3.5, color=k, lw=1.4, label=f"L{i}" if z is cc.st else None) for z in (cc.st, cc.sr)]
    a.plot(rr, lame(rr)[2]/P, "--", color=INK, lw=.9, label="Lamé"); a.plot(rr, lame(rr)[1]/P, "--", color=INK, lw=.9); a.text(1.55, 1.02, r"$\sigma_{\theta\theta}/p$", fontsize=8); a.text(1.55, -.5, r"$\sigma_{rr}/p$", fontsize=8); a.set_xlabel("$r/a$"); a.set_title("(c) radial profile", fontsize=9); a.legend(fontsize=7); done(g, "ring")
def convergence():
    def hist(t): return np.array([[float(z) for z in q.split()[:3]] for q in re.findall(r"(?m)^\d+\t.*", open(f"{V}/5_convergence/runs/{t}/log").read())])
    g, ax = plt.subplots(1, 3, figsize=(7., 2.7), constrained_layout=True); co = [INK, MUT, C[2], C[1], C[0]]
    for a, c, t in ((ax[0], "cant_L1", "(a) cantilever L1"), (ax[1], "ring_L2", "(b) ring L2")):
        for m, k in zip((0, 2, 5, 10, 20), co): h = hist(f"{c}_m{m}"); a.loglog(h[:, 0]+1, h[:, 1:].max(1), color=k, lw=1.3, label=f"$m={m}$")
        a.set_title(t, fontsize=9); a.set_xlabel("outer iteration"); a.set_ylim(3e-9, 3)
    ax[0].set_ylabel("largest residual"); ax[0].legend(fontsize=7)
    for nu, k in zip(("0.3", "0.45", "0.49", "0.499"), (C[0], C[2], C[1], INK)): h = hist(f"cant_L2_nu{nu}"); ax[2].loglog(h[:, 0]+1, h[:, 1:].max(1), color=k, lw=1.3, label=rf"$\nu={nu}$")
    ax[2].set_title(r"(c) cantilever L2, $m=20$", fontsize=9); ax[2].set_xlabel("outer iteration"); ax[2].set_ylim(3e-9, 3); ax[2].legend(fontsize=7); done(g, "../../validation/5_convergence/residuals")  # not in the report
if __name__ == "__main__":
    for q in (sys.argv[1:] or ["meshes", "uniaxial", "cantilever", "hole", "sxy125", "ring", "convergence"]): globals()[q]()
