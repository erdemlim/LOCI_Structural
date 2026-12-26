"""Figures of the 3D manufactured solution -> report/figures   (python3 report/scripts/figures3d.py)"""
import csv, os, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
R = os.path.realpath(os.path.dirname(os.path.abspath(__file__)) + "/.."); M = R + "/../validation/9_mms_3d"; sys.path[:0] = [M, M + "/../common"]
from raw import read
C = ["#257de0", "#f47230", "#00a07f"]; MUT = "#666666"
SEQ = LinearSegmentedColormap.from_list("seq", ["#eef4fc", "#9cc5f3", "#257de0", "#0b2e59"]); DIV = LinearSegmentedColormap.from_list("div", ["#0b3c7d", "#257de0", "#a9cdf5", "#f1f1f1", "#f9bf9f", "#f47230", "#8a2f05"])
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUT, "xtick.color": MUT, "ytick.color": MUT,
    "axes.grid": True, "grid.color": "#e8e8e8", "grid.linewidth": .6, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 8, "axes.titlesize": 10, "lines.linewidth": 1.8, "pdf.fonttype": 42})
def conv():
    D = [q for q in csv.DictReader(open(M + "/results.csv")) if q["problem"] == "waves_mixed"]
    f, ax = plt.subplots(1, 3, figsize=(6.6, 2.7), constrained_layout=True)
    for a, k, t, o in zip(ax, ("u", "s", "s_f"), ("(a) displacement, cells", "(b) stress, cells", "(c) stress, boundary faces"), ((2,), (1, 1.5), (1, 1.5))):
        for c, m, fam, lab in zip(C, "osD", "HDT", ("hexahedra, regular", "hexahedra, distorted", "tetrahedra")):
            q = [r for r in D if r["mesh"][0] == fam]; a.loglog([float(r["cells"])**(-1/3) for r in q], [float(r[k]) for r in q], color=c, marker=m, ms=5, mec="white", mew=.7, label=lab)
        h = np.array([.016, .13]); y0 = min(float(r[k]) for r in D)*.55
        for p, ls in zip(o, ("--", ":")): a.loglog(h, y0*(h/h[0])**p, color=MUT, lw=1, ls=ls); a.annotate("$h^{%g}$" % p, (h[1], y0*(h[1]/h[0])**p), color=MUT, xytext=(3, -3), textcoords="offset points", fontsize=8)
        a.set_title(t, fontsize=9); a.set_xlabel(r"$h=N^{-1/3}$"); a.set_xlim(.013, .24); a.grid(True, which="major")
    ax[0].set_ylabel(r"relative $L_2$ error [%]"); f.legend(*ax[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, 0), ncol=3)
    f.savefig(R + "/figures/mms3d.pdf", bbox_inches="tight"); plt.close(f)
def cube():
    F = read(M + "/runs/waves_mixed_H3", "Face"); s = F[:, 7:]*1e-6; n = 32; d = .5/n
    vm = np.sqrt(.5*((s[:, 0]-s[:, 1])**2+(s[:, 1]-s[:, 2])**2+(s[:, 2]-s[:, 0])**2)+3*(s[:, 3:]**2).sum(1))
    f = plt.figure(figsize=(6.6, 2.5))
    for i, (v, t, cm) in enumerate(((1e6*np.linalg.norm(F[:, 4:7], axis=1), r"$|\mathbf{w}|$ [$\mu$m]", SEQ), (s[:, 4], r"$\sigma_{xz}$ [MPa]", DIV), (vm, "von Mises stress [MPa]", SEQ))):
        a = f.add_subplot(1, 3, i+1, projection="3d"); m = abs(v).max(); nm = plt.Normalize(-m, m) if cm is DIV else plt.Normalize(v.min(), v.max()); P, K = [], []
        for ax, side in ((0, 1), (1, 0), (2, 1)):      # faces seen from (+x, -y, +z)
            k = abs(F[:, ax]-side) < 1e-9; b = [j for j in range(3) if j != ax]
            for x, c in zip(F[k, :3], v[k]):
                q = np.repeat(x[None], 4, 0); q[:, b[0]] += d*np.array([-1, 1, 1, -1]); q[:, b[1]] += d*np.array([-1, -1, 1, 1]); P.append(q); K.append(cm(nm(c)))
        a.add_collection3d(Poly3DCollection(P, facecolors=K, edgecolors=K, linewidths=.2)); a.set(xlim=(0, 1), ylim=(0, 1), zlim=(0, 1), xticks=[0, 1], yticks=[0, 1], zticks=[0, 1]); a.set_box_aspect((1, 1, 1)); a.view_init(24, -50); a.grid(False)
        a.set_xlabel("$x$", labelpad=-10); a.set_ylabel("$y$", labelpad=-10); a.set_zlabel("$z$", labelpad=-10); a.tick_params(pad=-3, labelsize=7); a.set_title(t, fontsize=9)
        b = f.colorbar(plt.cm.ScalarMappable(nm, cm), ax=a, orientation="horizontal", shrink=.7, pad=.08, aspect=18); b.outline.set_visible(False); b.ax.tick_params(labelsize=7)
    f.savefig(R + "/figures/mms3d_contour.png", bbox_inches="tight", dpi=300); plt.close(f)
conv(); cube()
