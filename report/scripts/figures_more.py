"""Problem sketches, mesh sequences, error maps and 3D views -> report/figures   (python3 report/scripts/figures_more.py [names])"""
import os, re, struct, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figures import *            # style, colours, load, contour, hexes, V, R
sys.path[:0] = [V + "/9_mms_3d", V + "/10_thermal_ring"]
from raw import read
from problems import exact, SOL, DT, X as XYZ
import sympy as sp
from vtu import read as vread
from scipy.spatial import cKDTree
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from matplotlib.patches import Polygon, Circle, Rectangle, Wedge
def bar(f, ax, nm, cm, **k):
    b = f.colorbar(plt.cm.ScalarMappable(nm, cm), ax=ax, **k); b.outline.set_visible(False); b.ax.tick_params(labelsize=7); b.locator = MaxNLocator(4); b.update_ticks(); return b
def norm(v, signed): m = np.max(np.abs(v)); return plt.Normalize(-m, m) if signed else plt.Normalize(np.min(v), np.max(v))
def done(f, n, ext="pdf"): f.savefig(f"{R}/figures/{n}.{ext}", bbox_inches="tight", pad_inches=.17 if n in ("meshes3d", "mms3d_error", "tank_contour", "thermal3d") else .05, dpi=300); plt.close(f)
# ---------- 2D: one polygon per cell
def polys(c, l):
    co, q = hexes(f"{V}/{c}/runs/{l}/fields.vtu"); out = []
    for h in q: p = co[h[np.argsort(co[h, 2])[:4]], :2]; m = p.mean(0); out.append(p[np.argsort(np.arctan2(*(p-m).T[::-1]))])
    return np.array(out)
def cells(ax, c, l, val, nm, cm, box=None, lw=.15):
    """val(Field) coloured cell by cell, as computed: no interpolation"""
    P2 = polys(c, l); F = load(c, l)[0]; d, i = cKDTree(np.c_[F.x, F.y]).query(P2.mean(1)); assert len(np.unique(i)) == len(i), "cells not matched"
    ax.add_collection(PolyCollection(P2, facecolors=cm(nm(val(F)[i])), edgecolors="#555555" if lw else "face", linewidths=lw or .1)); ax.set_aspect("equal"); ax.grid(False)
    ax.set_xlim(0, box or P2[..., 0].max()); ax.set_ylim(0, box or P2[..., 1].max())
def cantilever_levels():
    f, ax = plt.subplots(4, 1, figsize=(6., 5.6), constrained_layout=True, sharex=True); nm = plt.Normalize(-28, 28)
    for a, i in zip(ax, (1, 2, 3, 4)): cells(a, "2_cantilever", f"L{i}", lambda F: F.X/1e6, nm, DIV, lw=.2 if i < 4 else 0); a.set_title(f"L{i}, {80*4**(i-1)} cells", fontsize=9)
    bar(f, ax, nm, DIV, shrink=.6, aspect=25, pad=.01, extend="both").set_label(r"$\sigma_{xx}$ [MPa]"); done(f, "cantilever_levels", "png")
def hole_levels():
    f, ax = plt.subplots(1, 4, figsize=(7.2, 2.2), constrained_layout=True, sharey=True); nm = plt.Normalize(-3, 3)
    for a, i in zip(ax, (1, 2, 3, 4)): cells(a, "3_plate_hole", f"W40_L{i}", lambda F: F.st/P, nm, DIV, 3., .15 if i < 4 else 0); a.set_title(f"L{i}, {12*2**i} faces", fontsize=9)
    bar(f, ax, nm, DIV, shrink=.8, aspect=18, pad=.01).set_label(r"$\sigma_{\theta\theta}/\sigma_\infty$"); done(f, "hole_levels", "png")
def ring_error():
    from matplotlib.colors import LogNorm
    f, ax = plt.subplots(1, 4, figsize=(7.2, 2.2), constrained_layout=True, sharey=True); nm = LogNorm(1e-3, 10)
    for a, i in zip(ax, (1, 2, 3, 4)): cells(a, "4_lame_ring", f"L{i}", lambda F: np.maximum(100*abs(F.st-lame(F.r)[2])/P, 1.01e-3), nm, SEQ, lw=.12 if i < 4 else 0); a.set_title(f"L{i}, {8*2**(i-1)} radial cells", fontsize=9)
    b = f.colorbar(plt.cm.ScalarMappable(nm, SEQ), ax=ax, shrink=.8, aspect=18, pad=.01, extend="both"); b.outline.set_visible(False); b.ax.tick_params(labelsize=7); b.set_label(r"$|\sigma_{\theta\theta}-\sigma_{\theta\theta}^{\rm ex}|$ [% of $p$]"); done(f, "ring_error", "png")
def ablation():
    P2 = polys("1_uniaxial", "D3"); T = cKDTree(P2.mean(1)); f, ax = plt.subplots(4, 1, figsize=(6., 5.6), constrained_layout=True, sharex=True); nm = plt.Normalize(-2, 2)
    for a, (r, t) in zip(ax, (("base_sym", "(a) both terms omitted"), ("gf_sym", r"(b) with $\mathbf{g}_t\cdot\mathbf{d}$ only"), ("base_mix", r"(c) with $\mathbf{G}_t\mathbf{d}$ only"), (None, "(d) both terms"))):
        if r: D = np.array([q.split()[1:] for q in open(f"{V}/7_ablation/runs/distorted_{r}_D3/dump", errors="replace") if q.startswith("CC ")][-len(P2):], float); xy, s = D[:, :2], D[:, 6]
        else: F = load("1_uniaxial", "D3")[0]; xy, s = np.c_[F.x, F.y], F.T
        i = cKDTree(xy).query(P2.mean(1))[1]; assert len(np.unique(i)) == len(P2); s = 100*s[i]/P; print("ablation", r, "max cell |sxy| %.3g %%" % abs(s).max())
        a.add_collection(PolyCollection(P2, facecolors=DIV(nm(s)), edgecolors="#888888", linewidths=.1)); a.set_xlim(0, 1); a.set_ylim(0, .2); a.set_aspect("equal"); a.grid(False); a.set_title(t, fontsize=9)
    bar(f, ax, nm, DIV, shrink=.6, aspect=25, pad=.01).set_label(r"$\sigma_{xy}/\sigma_0$ [%], exact: 0"); done(f, "uniaxial_ablation", "png")
def bodyforce():
    f, ax = plt.subplots(1, 2, figsize=(6.4, 2.6), constrained_layout=True); x = np.linspace(0, 1, 2); ax[0].plot(x, 1-x, "--", color=INK, lw=1, label="exact"); hs, er = [], []
    for i, k, m in zip((1, 2, 3), (C[1], C[2], C[0]), "osD"):
        A = read(f"{V}/6_checks/runs/body_L{i}", "Cell"); o = np.argsort(A[:, 0]); e = 100*(A[o, 7]/1e6-(1-A[o, 0])); h = 2*A[:, 0].min(); hs.append(h); er.append(abs(e).max())
        if i == 1: ax[0].plot(A[o, 0], A[o, 7]/1e6, m, color=k, ms=4.5, mec="white", mew=.5, label="cells, $h/L=0.1$")
        ax[1].plot(A[o, 0], e, m+"-", color=k, ms=3.5, lw=1, label=f"$h/L={h:.3g}$")
    ax[0].set_title(r"(a) $\sigma_{xx}/(bL)$", fontsize=9); ax[1].set_title(r"(b) error of $\sigma_{xx}$ in the cells [% of $bL$]", fontsize=9); [a.set_xlabel("$x/L$") for a in ax]; [a.legend(fontsize=7) for a in ax]; print("end cells", hs, er); done(f, "bodyforce")
# ---------- 3D: boundary faces of the mesh, coloured with the values of the scheme on the boundary faces
def surface(run):
    path = f"{V}/{run}/fields.vtu"; raw = open(path, "rb").read(); base = raw.find(b"_", raw.find(b"<AppendedData encoding='raw'>"))+1
    def arr(n, t): m = next(m for m in re.findall(rb"<DataArray[^>]*>", raw) if b"Name='"+n+b"'" in m); b = base+int(re.search(rb"offset='(\d+)'", m)[1]); return np.frombuffer(raw[b+4:b+4+struct.unpack("<I", raw[b:b+4])[0]], t)
    X = vread(path)["Position"].astype(float); con, off, ty = arr(b"connectivity", "<i4"), arr(b"offsets", "<i4"), arr(b"types", "u1"); T = {12: [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)], 10: [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)]}; cnt = {}; s = 0
    for e, t in zip(off, ty):
        n = con[s:e]; s = e
        for q in T[int(t)]: k = n[list(q)]; key = tuple(sorted(k)); cnt[key] = None if key in cnt else k
    faces = [k for k in cnt.values() if k is not None]; F = read(f"{V}/{run}", "Face"); cen = np.array([X[k].mean(0) for k in faces]); d, i = cKDTree(F[:, :3]).query(cen)
    assert len(faces) == len(F) and len(np.unique(i)) == len(i), (run, len(faces), len(F)); return X, faces, F[i]
def view(a, X, faces, F, col, nm=None, cm=None, lw=.1, ec="face", cam=(24, -50), move=None, lim=((0, 1),)*3):
    a.set_proj_type("ortho"); e, z = np.radians(cam); eye = np.array([np.cos(e)*np.cos(z), np.cos(e)*np.sin(z), np.sin(e)]); mid = X.mean(0); P3, K = [], []
    for j, k in enumerate(faces):
        p = X[k]; n = np.cross(p[1]-p[0], p[2]-p[0]); n = n if n @ (p.mean(0)-mid) > 0 else -n
        if n @ eye <= 0 and move is None and lim[0][1] == 1: continue
        P3.append(p if move is None else p+move[k]); K.append(col if isinstance(col, str) else cm(nm(col[j])))
    a.add_collection3d(Poly3DCollection(P3, facecolors=K, edgecolors=K if ec == "face" else ec, linewidths=lw)); a.set(xlim=lim[0], ylim=lim[1], zlim=lim[2]); a.set_box_aspect([l[1]-l[0] for l in lim]); a.view_init(*cam); a.grid(False)
def axes(a, on=True):
    if not on: a.set_axis_off(); return
    a.set(xticks=[0, 1], yticks=[0, 1], zticks=[0, 1]); a.tick_params(pad=-3, labelsize=7); [s(l, labelpad=-11) for s, l in ((a.set_xlabel, "$x$"), (a.set_ylabel, "$y$"), (a.set_zlabel, "$z$"))]
def meshes3d():
    f = plt.figure(figsize=(6.8, 2.5))
    for i, (r, t) in enumerate((("H2", "(a) hexahedra, regular"), ("D2", "(b) hexahedra, distorted"), ("T2", "(c) tetrahedra"))):
        a = f.add_subplot(1, 3, i+1, projection="3d"); X, q, F = surface(f"9_mms_3d/runs/waves_mixed_{r}"); 
        if r == "D2":      # interior nodes moved: show the first layer of cells below the surface as a cut at y=0.5
            q, X = cut(f"9_mms_3d/runs/waves_mixed_{r}"), X
        view(a, X, q, F, "#e6f0fb", lw=.35, ec=C[0]) if r != "D2" else view(a, X, q, F, "#e6f0fb", lw=.35, ec=C[0], move=0*X); axes(a); a.set_title(t, fontsize=9)
    done(f, "meshes3d", "png")
def cut(run):
    """boundary of the cells with centre y > 0.5"""
    path = f"{V}/{run}/fields.vtu"; X, h = hexes(path); h = h[X[h].mean(1)[:, 1] > .5]; cnt = {}
    for n in h:
        for q in ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)): k = n[list(q)]; key = tuple(sorted(k)); cnt[key] = None if key in cnt else k
    return [k for k in cnt.values() if k is not None]
def row3(name, runs, fn, titles, signed, unit=None, share=True):
    f = plt.figure(figsize=(6.8, 2.6*len(fn))); 
    S = [surface(r) for r in runs]
    for i, g in enumerate(fn):
        vals = [g(F) for _, _, F in S]; nm = norm(np.concatenate(vals), signed[i])
        for j, ((X, q, F), v) in enumerate(zip(S, vals)):
            a = f.add_subplot(len(fn), len(S), i*len(S)+j+1, projection="3d"); cm = DIV if signed[i] else SEQ; n1 = nm if share else norm(v, signed[i]); view(a, X, q, F, v, n1, cm); axes(a); a.set_title(titles[i][j], fontsize=9); bar(f, a, n1, cm, orientation="horizontal", shrink=.7, pad=.08, aspect=18)
    done(f, name, "png")
def mms_error():
    ex = exact("waves"); sc = abs(ex(*np.random.default_rng(0).random((3, 20000)))[:, 7]).max()
    row3("mms3d_error", [f"9_mms_3d/runs/waves_mixed_{m}" for m in ("H3", "D3", "T3")], [lambda F: F[:, 11]/1e6, lambda F: np.clip(100*(F[:, 11]-ex(*F[:, :3].T)[:, 7])/sc, -10, 10)],
         [[r"$\sigma_{xz}$ [MPa], hexahedra", "distorted", "tetrahedra"], ["error [% of max.]", "error, distorted", "error, tetrahedra"]], [True, True], share=False)
def one3(name, run, items):
    f = plt.figure(figsize=(6.8, 2.6)); X, q, F = surface(run)
    for j, (g, t, s) in enumerate(items):
        a = f.add_subplot(1, len(items), j+1, projection="3d"); v = g(F); nm = norm(v, s); view(a, X, q, F, v, nm, DIV if s else SEQ); axes(a); a.set_title(t, fontsize=9); bar(f, a, nm, DIV if s else SEQ, orientation="horizontal", shrink=.7, pad=.08, aspect=18)
    done(f, name, "png")
def tank():
    e = exact("tank"); one3("tank_contour", "9_mms_3d/runs/tank_H3", [(lambda F: -F[:, 7:10].mean(1)/1e6, r"$-\frac{1}{3}\,{\rm tr}\,\sigma$ [MPa]", False), (lambda F: 1e6*F[:, 5], r"$v$ [$\mu$m]", False),
         (lambda F: 100*np.linalg.norm(F[:, 4:7]-e(*F[:, :3].T)[:, :3], axis=1)/np.linalg.norm(e(*F[:, :3].T)[:, :3], axis=1).max(), r"error of $\mathbf{w}$ [% of max.]", False)])
def vmis(F): s = F[:, 7:]; return np.sqrt(.5*((s[:, 0]-s[:, 1])**2+(s[:, 1]-s[:, 2])**2+(s[:, 2]-s[:, 0])**2)+3*(s[:, 3:]**2).sum(1))
def thermal3d():
    e = exact("thermal"); one3("thermal3d", "9_mms_3d/runs/thermal_H3", [(lambda F: 2*np.cos(F[:, 0]+2*F[:, 1]-F[:, 2]), r"$\Delta T$ [K], prescribed", True), (lambda F: F[:, 7]/1e6, r"$\sigma_{xx}$ [MPa]", True), (lambda F: 100*(F[:, 7]-e(*F[:, :3].T)[:, 3])/abs(e(*F[:, :3].T)[:, 3]).max(), r"error of $\sigma_{xx}$ [% of max.]", True)])
def thermal_fields():
    import importlib.util; spec = importlib.util.spec_from_file_location("tr", V + "/10_thermal_ring/analyse.py"); tr = importlib.util.module_from_spec(spec); spec.loader.exec_module(tr)
    A = read(V + "/10_thermal_ring/runs/L5", "Cell"); F = read(V + "/10_thermal_ring/runs/L5", "Face"); F = F[abs(F[:, 2]-A[0, 2]) < 1e-6]; Z = Field(np.vstack((A, F))); f, ax = plt.subplots(2, 2, figsize=(6.4, 5.4), constrained_layout=True)
    for a, v, t in zip(ax.flat, (100*np.log(2/Z.r)/np.log(2), 1e3*Z.ur, Z.sr/tr.S0, Z.vm/tr.S0), (r"$\Delta T$ [K], prescribed", "$u_r$ [mm]", r"$\sigma_{rr}/\sigma_T$", r"$\sigma_{vM}/\sigma_T$")): contour(a, Z.x, Z.y, v, t, signed=False, hole=1.)
    done(f, "thermal_ring_fields", "png")
def strain():
    from figures_exp import field
    Q = np.load(V + "/11_experiment/points.npz"); x, y = Q["x"], Q["y"]; f, ax = plt.subplots(4, 1, figsize=(6.6, 6.), constrained_layout=True, sharex=True)
    for i, (c, l, n) in enumerate(((0, (0, 1000), "xx"), (1, (-500, 200), "yy"))):
        for j, (S, w) in enumerate(((Q["Sm"], "measured"), (Q["Sc"], "computed"))): k = np.isfinite(S[:, c]); field(f, ax[2*i+j], x[k], y[k], S[k, c], l, SEQ if c == 0 else SEQ.reversed(), rf"$\varepsilon_{{{n}}}$ {w} [$10^{{-6}}$]")
    ax[-1].set_xlabel("$x$ [mm]"); done(f, "experiment_strain", "png")
def specimen3d():
    """own parallel projection; faces drawn from back to front, seen from the front face"""
    f, ax = plt.subplots(3, 1, figsize=(6.6, 6.6), constrained_layout=True); eye = np.array([-.35, -.55, .76]); eye /= np.linalg.norm(eye)
    r = np.cross([0, 1, 0], eye); r /= np.linalg.norm(r); up = np.cross(eye, r); nm = plt.Normalize(0, 3.7)
    for a, (lv, t, xm) in zip(ax, (("L2", "(a) mesh L2", 99), ("L4", r"(b) $\sigma_{vM}/\sigma_0$, mesh L4", 99), ("L4", r"(c) as (b), near the hole", 16))):
        X, q, F = surface(f"11_experiment/runs/{lv}"); X = 1e3*X; v = vmis(F)/106.26e6; keep = [k for k in range(len(q)) if X[q[k], 0].mean() < xm]; keep.sort(key=lambda k: X[q[k]].mean(0) @ eye)
        P2 = [np.c_[X[q[k]] @ r, X[q[k]] @ up] for k in keep]; mesh = lv == "L2"; a.add_collection(PolyCollection(P2, facecolors="#e6f0fb" if mesh else SEQ(nm(v[keep])), edgecolors=C[0] if mesh else "face", linewidths=.35 if mesh else .1, rasterized=True))
        Q = np.vstack(P2); a.set_xlim(Q[:, 0].min()-.5, Q[:, 0].max()+.5); a.set_ylim(Q[:, 1].min()-.5, Q[:, 1].max()+.5); a.set_aspect("equal"); a.axis("off"); a.set_title(t, fontsize=9)
        if not mesh: print("specimen max vM/s0 %s %.3f" % (lv, v.max()))
    b = f.colorbar(plt.cm.ScalarMappable(nm, SEQ), ax=ax[1:], shrink=.7, aspect=22, pad=.01); b.outline.set_visible(False); b.ax.tick_params(labelsize=7); done(f, "specimen3d", "png")
def overview():
    f, ax = plt.subplots(1, 2, figsize=(6.8, 3.), constrained_layout=True); r, h, t, m = table("4_lame_ring"), table("10_thermal_ring"), table("2_cantilever"), [q for q in table("9_mms_3d") if q["problem"] == "waves_mixed"]
    a = ax[0]; n = lambda q: [1/(8*2**i) for i in range(len(q))]; H = [q for q in m if q["mesh"][0] == "H"]; K = [q["cells"]**(-1/3) for q in H]
    for x, y, l, k, mk in ((n(r), [q["ur_l2_pct"] for q in r], "ring, pressure", C[0], "o"), (n(h), [q["ur"] for q in h], "ring, heated", C[1], "s"), (K, [q["u"] for q in H], "manufactured, hexahedra", C[2], "D"), ([.5/q["ny"]*2 for q in t], [100*abs(q["tip_timo"]/.99319-1) for q in t], "cantilever, tip", INK, "^")): a.loglog(x, y, mk+"-", color=k, ms=4.5, mec="white", mew=.5, lw=1.3, label=l)
    a.set_title("(a) displacement error [%]", fontsize=9); a = ax[1]; W = [q for q in table("3_plate_hole") if q["mesh"].startswith("W40")][:3]
    for x, y, l, k, mk in ((n(r), [q["sth_a_err_pct"] for q in r], r"ring, pressure, $r=a$", C[0], "o"), (n(h), [q["e_sa"] for q in h], "ring, heated, $r=a$", C[1], "s"), (K, [q["s_f"] for q in H], "manufactured, hexahedra", C[2], "D"), ([1/q["nhole"] for q in W], [100*abs(q["Kt"]/3.0051-1) for q in W], r"plate $W=40a$, $K_t$", INK, "^")): a.loglog(x, y, mk+"-", color=k, ms=4.5, mec="white", mew=.5, lw=1.3, label=l)
    a.set_title("(b) stress error on the boundary [%]", fontsize=9)
    for a, y0 in zip(ax, (.0008, .008)): x = np.array([1/128, 1/16]); a.loglog(x, y0*(x/x[0])**2, "--", color=MUT, lw=.9); a.annotate("$h^2$", (x[1], y0*64), color=MUT, fontsize=8, xytext=(3, -4), textcoords="offset points"); a.set_xlabel("relative cell size $h$"); a.legend(fontsize=7)
    done(f, "overview")
def setups():
    f, ax = plt.subplots(2, 3, figsize=(7.2, 4.3), constrained_layout=True); G = "#e6f0fb"; AR = dict(arrowstyle="-|>", color=C[1], lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=8)
    ar = lambda a, p, q: a.annotate("", q, p, arrowprops=AR); tx = lambda a, x, y, s, **k: a.text(x, y, s, fontsize=8, **{"ha": "center", "va": "center", **k})
    sym = lambda a, p, q: a.plot(*zip(p, q), color=C[0], lw=1.6, ls=(0, (6, 1.5, 1, 1.5)))
    for a in ax.flat: a.axis("off"); a.set_aspect("equal")
    a = ax[0, 0]; a.add_patch(Rectangle((0, 0), 1, .3, fc=G, ec=INK)); sym(a, (0, 0), (0, .3)); sym(a, (0, 0), (1, 0)); [ar(a, (1, y), (1.16, y)) for y in (.04, .11, .19, .26)]; tx(a, 1.1, .4, r"$\sigma_0$"); tx(a, .5, .15, r"$L\times H$"); tx(a, .5, -.1, "symmetry"); a.set_title("(a) bar in tension", fontsize=9); a.set_xlim(-.1, 1.3); a.set_ylim(-.3, .6)
    a = ax[0, 1]; a.add_patch(Rectangle((0, 0), 1, .24, fc=G, ec=INK)); a.add_patch(Rectangle((-.06, -.08), .06, .4, fc="none", ec=INK, hatch="////", lw=0)); a.plot([0, 0], [-.08, .32], color=INK, lw=1.8); [ar(a, (1.04, y), (1.04, y+.1)) for y in (.0, .13)]; tx(a, 1.12, .12, "$P$"); tx(a, .5, .12, r"$L=5H$"); a.set_title("(b) clamped beam", fontsize=9); a.set_xlim(-.1, 1.3); a.set_ylim(-.3, .6)
    a = ax[0, 2]; t = np.linspace(np.pi/2, 0, 40); a.add_patch(Polygon(np.r_[[(0, 1)], np.c_[.3*np.cos(t), .3*np.sin(t)], [(1, 0), (1, 1)]], fc=G, ec=INK)); sym(a, (0, .3), (0, 1)); sym(a, (.3, 0), (1, 0)); [ar(a, (1, y), (1.14, y)) for y in (.1, .35, .6, .85)]; tx(a, 1.12, 1.03, r"$\sigma_\infty$"); a.annotate("", (.3*np.cos(.8), .3*np.sin(.8)), (0, 0), arrowprops=dict(arrowstyle="->", color=INK, lw=.8)); tx(a, .06, .16, "$a$"); tx(a, .6, .6, r"$W\times W$"); a.set_title("(c) plate with a hole", fontsize=9); a.set_xlim(-.1, 1.25); a.set_ylim(-.1, 1.1)
    a = ax[1, 0]; a.add_patch(Wedge((0, 0), 1, 0, 90, width=.5, fc=G, ec=INK)); sym(a, (.5, 0), (1, 0)); sym(a, (0, .5), (0, 1)); [ar(a, (.34*np.cos(q), .34*np.sin(q)), (.5*np.cos(q), .5*np.sin(q))) for q in np.radians((12, 34, 56, 78))]; tx(a, .14, .1, r"$p$ or $\Delta T_a$"); tx(a, .54, .54, r"$a\leq r\leq b$", rotation=-45); a.set_title("(d) ring", fontsize=9); a.set_xlim(-.1, 1.25); a.set_ylim(-.1, 1.1)
    def cube(a, col=G):
        s = np.array([.32, .22])
        for p in ([(0, 0), (.7, 0), (.7, .7), (0, .7)], [(.7, 0), (.7+s[0], s[1]), (.7+s[0], .7+s[1]), (.7, .7)], [(0, .7), (.7, .7), (.7+s[0], .7+s[1]), (s[0], .7+s[1])]): a.add_patch(Polygon(p, fc=col, ec=INK, lw=1))
        a.set_xlim(-.25, 1.25); a.set_ylim(-.2, 1.2)
    a = ax[1, 1]; cube(a); tx(a, .35, .42, r"$\mathbf{f}(x,y,z)$"); tx(a, .35, .24, r"$\mathbf{w}_B$, $\mathbf{t}_B$ given"); a.set_title("(e) manufactured solution", fontsize=9)
    a = ax[1, 2]; cube(a, "#d6e8fa"); a.plot([-.25, 1.25], [1.08, 1.08], color=C[0], lw=1.4); tx(a, 1.12, 1.14, "$y=H$"); ar(a, (.35, .55), (.35, .3)); tx(a, .47, .42, r"$\rho g$"); [ar(a, (-.02-l, y), (-.0, y)) for y, l in ((.1, .2), (.3, .16), (.5, .12))]; tx(a, -.12, .68, "$p(y)$"); a.set_title("(f) submerged block", fontsize=9)
    done(f, "setups")
if __name__ == "__main__":
    for q in (sys.argv[1:] or "setups meshes3d ablation cantilever_levels hole_levels ring_error bodyforce mms_error tank thermal3d thermal_fields strain specimen3d overview".split()): print(q, flush=True); globals()[q]()
