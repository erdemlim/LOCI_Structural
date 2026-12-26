"""Measured (DIC) against computed displacement of the tensile specimen -> results.csv, comparison.txt, points.npz
   python3 11_experiment/compare.py [level]
Rules fixed beforehand: elastic constants are nominal (E=210 GPa, nu=0.3), nothing is fitted but the rigid motion (two translations
and one rotation, which the measurement does not define); points closer than 0.6 mm (one point spacing) to the hole or an edge are left
out, since a facet that overlaps an edge is not reliable."""
import csv, os, sys
import numpy as np
from scipy.interpolate import CloughTocher2DInterpolator
from scipy.spatial import cKDTree
C = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, C + "/../common")
from raw import read
SIG = 106.26; CUT = .6; GAUGE = 1.5       # MPa; mm; mm, radius of the virtual strain gauge
def measured():
    d = np.loadtxt(C + "/data/20231116_displacements_raw.csv", delimiter=",", skiprows=1); x, y = d[:, 0]-40, d[:, 1]-10     # hole centre at (40, 10) in the data
    ok = (np.hypot(x, y) > 4+CUT) & (abs(y) < 10.025-CUT) & (abs(x) < 40); return x[ok], y[ok], 1e3*d[ok, 2], 1e3*d[ok, 3], len(d)    # um
def computed(level):
    """u, v [um] on the front face as functions of (x, y) [mm], by symmetry"""
    F = read(f"{C}/runs/{level}", "Face"); f = F[abs(F[:, 2]-F[:, 2].max()) < 1e-9]; X, Y, U, V = 1e3*f[:, 0], 1e3*f[:, 1], 1e6*f[:, 4], 1e6*f[:, 5]
    P, A, B = [], [], []
    for sx in (1, -1):
        for sy in (1, -1): k = X < 47; P.append(np.c_[sx*X, sy*Y][k]); A.append(sx*U[k]); B.append(sy*V[k])
    P = np.vstack(P); return [CloughTocher2DInterpolator(P, np.concatenate(q)) for q in (A, B)]
def align(x, y, du, dv, robust=False):
    """remove the rigid motion a - c y, b + c x from the difference"""
    n = len(x); M = np.r_[np.c_[np.ones(n), np.zeros(n), -y], np.c_[np.zeros(n), np.ones(n), x]]; p = np.linalg.lstsq(M, np.r_[du, dv], rcond=None)[0]; e = np.r_[du, dv]-M@p; return e[:n], e[n:], p
def strain(x, y, u, v):
    """plane fit in the virtual gauge around each point: exx, eyy, gxy [1e-6]; nan where the gauge has too few points"""
    T = cKDTree(np.c_[x, y]); S = np.full((len(x), 3), np.nan)
    for i, k in enumerate(T.query_ball_point(np.c_[x, y], GAUGE)):
        if len(k) < 10: continue
        a, b = np.linalg.lstsq(np.c_[np.ones(len(k)), x[k]-x[i], y[k]-y[i]], np.c_[u[k], v[k]], rcond=None)[0][1:]; S[i] = 1e3*a[0], 1e3*b[1], 1e3*(b[0]+a[1])
    return S
def Kt(level):
    F = read(f"{C}/runs/{level}", "Face"); x, y, z = 1e3*F[:, :3].T; k = (abs(np.hypot(x, y)-4) < .02) & (x < y); th = np.arctan2(x[k], y[k]); u = np.unique(th.round(4)); out = {}
    for name, sel in (("mid", z[k] < z[k].min()+1e-6), ("front", z[k] > z[k].max()-1e-6)):
        a, b = (F[k, 7][sel & (abs(th-t) < 2e-4)].mean()/1e6 for t in u[:2]); out[name] = (a*u[1]**2-b*u[0]**2)/(u[1]**2-u[0]**2)/SIG
    return out
def main(level):
    x, y, u, v, N = measured(); fu, fv = computed(level); U, V = fu(x, y), fv(x, y); eu, ev, p = align(x, y, u-U, v-V); um, vm = U+eu, V+ev
    r2 = lambda m, c: np.corrcoef(m, c)[0, 1]**2; out = [f"mesh {level}; {len(x)} of {N} points used; removed shift ({p[0]:.2f}, {p[1]:.2f}) um, rotation {1e3*p[2]:.1f} urad"]
    for n, m, c, e in (("u", um, U, eu), ("v", vm, V, ev)): out.append(f"{n}: range {np.ptp(c):.2f} um, rms difference {np.sqrt((e**2).mean()):.3f} um = {100*np.sqrt((e**2).mean())/np.ptp(c):.1f}% of the range, median |difference| {np.median(abs(e)):.3f} um, R2 {r2(m, c):.4f}, slope measured/computed {np.polyfit(c, m, 1)[0]:.3f}")
    Sm, Sc = strain(x, y, u, v), strain(x, y, U, V); g = np.isfinite(Sm[:, 0])
    for j, n in enumerate(("exx", "eyy", "gxy")): d = (Sm-Sc)[g, j]; out.append(f"{n}: computed {Sc[g, j].min():.0f}..{Sc[g, j].max():.0f}, rms difference {np.sqrt((d**2).mean()):.0f}e-6, median |d| {np.median(abs(d)):.0f}e-6")
    for n, k in (("left  far field (-35<x<-20)", (x > -35) & (x < -20)), ("right far field (20<x<35)", (x > 20) & (x < 35)), ("both", (abs(x) > 20) & (abs(x) < 35))):
        out.append(f"{n}: exx measured {Sm[k & g, 0].mean():.0f}, computed {Sc[k & g, 0].mean():.0f}, ratio {Sm[k & g, 0].mean()/Sc[k & g, 0].mean():.3f}; eyy measured {Sm[k & g, 1].mean():.0f}, computed {Sc[k & g, 1].mean():.0f}")
    for lo, hi in ((5, 6), (6, 7), (7, 8.5)):
        for n, k in (("y>0", (abs(x) < 1) & (y > lo) & (y < hi)), ("y<0", (abs(x) < 1) & (-y > lo) & (-y < hi))): out.append(f"ligament |x|<1, {lo}<|y|<{hi}, {n}: exx measured {np.median(Sm[k & g, 0]):.0f}, computed {np.median(Sc[k & g, 0]):.0f} (n={int((k & g).sum())})")
    return out, dict(x=x, y=y, um=um, vm=vm, U=U, V=V, Sm=Sm, Sc=Sc)
if __name__ == "__main__":
    rows = []; pts = {}
    for l in ("L1", "L2", "L3", "L4"):
        if not os.path.exists(f"{C}/runs/{l}/status"): continue
        k = Kt(l); fu, fv = computed(l); q = dict(mesh=l, cells=len(read(f"{C}/runs/{l}", "Cell")), kt_mid=k["mid"], kt_front=k["front"], u40=float(fu(38., 0.)), v10=float(fv(0.05, 9.4))); rows.append(q)
    K = ("kt_mid", "kt_front", "u40", "v10")
    for a, b, c in zip(rows, rows[1:], rows[2:]):
        for k in K: c["p_"+k] = round(float(np.log2(abs((b[k]-a[k])/(c[k]-b[k])))), 2)
    with open(C + "/results.csv", "w") as f: w = csv.DictWriter(f, ["mesh", "cells"]+[a+k for k in K for a in ("", "p_")]); w.writeheader(); w.writerows(rows)
    print(*rows, sep="\n"); out, P = main(sys.argv[1] if len(sys.argv) > 1 else rows[-1]["mesh"]); open(C + "/comparison.txt", "w").write("\n".join(out)+"\n"); np.savez_compressed(C + "/points.npz", **P); print("\n".join(out))
