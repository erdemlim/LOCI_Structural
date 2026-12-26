"""Error tables for all cases -> <case>/results.csv.

Uses the values the scheme itself computes (raw.py): cell centres and boundary-face
centres.  The nodal fields of `extract` are averages of these and add their own
first-order error at edges, so they are for pictures only."""
import csv, os, re, sys
import numpy as np
V = os.path.realpath(os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, V + "/common")
from raw import read
E, NU, P = 210e9, .3, 1e6; MU = E/2/(1+NU)
class Field:
    """x y w(size) u v X=sxx Y=syy Z=szz T=sxy, plus polar components"""
    def __init__(s, A):
        s.x, s.y, s.w, s.u, s.v = A[:, 0], A[:, 1], A[:, 3], A[:, 4], A[:, 5]; s.X, s.Y, s.Z, s.T = A[:, 7], A[:, 8], A[:, 9], A[:, 10]
        s.r = np.hypot(s.x, s.y); c, n = s.x/s.r, s.y/s.r; s.th = np.degrees(np.arctan2(s.y, s.x))
        s.sr = s.X*c*c+s.Y*n*n+2*s.T*n*c; s.st = s.X*n*n+s.Y*c*c-2*s.T*n*c; s.srt = (s.Y-s.X)*n*c+s.T*(c*c-n*n); s.ur = s.u*c+s.v*n
        s.vm = np.sqrt(.5*((s.X-s.Y)**2+(s.Y-s.Z)**2+(s.Z-s.X)**2)+3*s.T**2)
    def l2(s, e, m=slice(None)): return np.sqrt((e[m]**2*s.w[m]).sum()/s.w[m].sum())
def load(case, lv):
    """cells, side faces (front+back dropped), info"""
    d = f"{V}/{case}/runs/{lv}"; C, F = read(d, "Cell"), read(d, "Face"); z = C[0, 2]; F = F[abs(F[:, 2]-z) < 1e-6]
    st = open(d + "/status").read().split(); assert st[0] == "0", (case, lv, st)
    return Field(C), Field(F), dict(mesh=lv, cells=len(C), iters=int(st[1]), sec=float(st[2][:-2])/1e3)
def order(rows, key, ref=0.0):
    for a, b in zip(rows, rows[1:]): b["p_" + key] = round(float(np.log2(abs(a[key]-ref)/abs(b[key]-ref))), 2)
def richardson(K):
    p = np.log2((K[-2]-K[-3])/(K[-1]-K[-2])); return p, K[-1]+(K[-1]-K[-2])/(2**p-1)
def on_axis(t, v, at):
    """value on a symmetry plane from the two nearest face rows; v is even in the distance"""
    p = abs(t-at).round(6); u = np.unique(p)[:2]; a, b = (v[p == q].mean() for q in u); return (a*u[1]**2-b*u[0]**2)/(u[1]**2-u[0]**2)
def save(case, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(f"{V}/{case}/results.csv", "w") as f: w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
    print("\n" + case); print(" ".join("%11s" % k[:11] for k in keys))
    for r in rows: print(" ".join("%11s" % (("%.5g" % r[k]) if isinstance(r.get(k), float) else r.get(k, "")) for k in keys))
kirsch = lambda r, t: ((1-r**-2.)/2+(1-4*r**-2.+3*r**-4.)/2*np.cos(2*t), (1+r**-2.)/2-(1+3*r**-4.)/2*np.cos(2*t), -(1+2*r**-2.-3*r**-4.)/2*np.sin(2*t))
def uniaxial():
    out = []
    for lv in ("L1", "L2", "L3", "D1", "D2", "D3"):
        C, F, q = load("1_uniaxial", lv)
        for n, f in (("cell", C), ("face", F)):
            q[n+"_s_max_pct"] = 100*max(abs(a/P-b).max() for a, b in ((f.X, 1), (f.Y, 0), (f.Z, NU), (f.T, 0)))
            q[n+"_u_max_pct"] = 100*max(abs(f.u-(1-NU**2)*P/E*f.x).max(), abs(f.v+NU*(1+NU)*P/E*f.y).max())/((1-NU**2)*P/E)
        out.append(q)
    save("1_uniaxial", out)
def cantilever():
    L, H = 1., .2; I = H**3/12; tim = P*H*L**3/(3*E/(1-NU**2)*I) + P*L/(5/6*MU); beam = P*H*(L/2)*(H/2)/I; out = []
    for i in range(1, 6):
        C, F, q = load("2_cantilever", f"L{i}"); e = F.x > L-1e-9; near = abs(F.x-.5) < .75/(10*2**i); b, t = near & (F.y < 1e-9), near & (F.y > H-1e-9); w = F.x < 1e-9
        assert b.sum() == t.sum() == 2
        q.update(ny=2*2**i, tip_m=(F.v*F.w)[e].sum()/F.w[e].sum()); q["tip_timo"] = q["tip_m"]/tim
        q["sx_beam"] = (F.X[b].mean()-F.X[t].mean())/2/beam
        q["shear_reaction"] = -(F.T*F.w)[w].sum()/(P*F.w[e].sum()); out.append(q)
    order(out, "tip_timo", .99319); order(out, "sx_beam", 1.)
    print("cantilever Richardson p=%.2f tip=%.5f" % richardson([q["tip_timo"] for q in out])); save("2_cantilever", out)
def hole():
    out = []
    for W, ref in ((10, 3.0858), (40, 3.0051)):
        rows = []
        for i in range(1, 5):
            C, F, q = load("3_plate_hole", f"W{W}_L{i}"); m = C.r < 3; h = F.r < 1.0001; q["nhole"] = 12*2**i
            q["Kt"], q["Kmin"] = on_axis(F.th[h], F.st[h], 90)/P, on_axis(F.th[h], F.st[h], 0)/P
            q["cell_sth_l2_pct"] = 100*C.l2(C.st/P-kirsch(C.r, np.radians(C.th))[1], m)
            q["edge_sth_rms_pct"] = 100*np.sqrt(np.mean((F.st/P-kirsch(F.r, np.radians(F.th))[1])[h]**2)); rows.append(q)
        order(rows, "Kt", ref); print("W%d Richardson: p=%.2f Kt_inf=%.4f " % (W, *richardson([q["Kt"] for q in rows])), "FEM", ref)
        if W == 40: order(rows, "cell_sth_l2_pct"); order(rows, "edge_sth_rms_pct")
        out += rows
    save("3_plate_hole", out)
def lame(r):
    k = P/3; return k*(1+NU)/E*((1-2*NU)*r+4/r), k*(1-4/r**2), k*(1+4/r**2)
def ring():
    out = []
    for i in range(1, 6):
        C, F, q = load("4_lame_ring", f"L{i}"); U, SR, ST = lame(C.r); h = 1/(4*2**i); inn = (C.r > 1.13) & (C.r < 1.87); a = F.r < 1.0001; b = F.r > 1.96; ref = np.sqrt((ST**2*C.w).sum()/C.w.sum())
        q.update(nr=4*2**i, ur_l2_pct=100*C.l2(C.ur/U-1), sth_l2_pct=100*C.l2(C.st-ST)/ref, srr_l2_pct=100*C.l2(C.sr-SR)/ref, sth_int_pct=100*C.l2(C.st-ST, inn)/ref, srr_int_pct=100*C.l2(C.sr-SR, inn)/ref,
                 sth_a=F.st[a].mean()/P, sth_a_err_pct=100*abs(F.st/lame(F.r)[2]-1)[a].mean(), ur_a_err_pct=100*abs(F.ur/lame(F.r)[0]-1)[a].mean()); out.append(q)
    for k in [k for k in out[0] if k.endswith("_pct")]: order(out, k)
    save("4_lame_ring", out)
if __name__ == "__main__": uniaxial(); cantilever(); hole(); ring()
