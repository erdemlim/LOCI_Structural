"""Ring with a logarithmic temperature profile, plane strain -> results.csv   (python3 10_thermal_ring/analyse.py)
Exact: Timoshenko & Goodier, thick cylinder with steady radial heat flow, ends held."""
import csv, os, sys
import numpy as np
C = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, C + "/../common")
from raw import read
E, NU, AL, DT, L2 = 210e9, .3, 1.2e-5, 100., np.log(2.); S0 = E*AL*DT/(2*(1-NU))     # a=1, b=2; stresses are scaled with S0
def exact(r):
    T = DT*(1-np.log(r)/L2); k = E*AL*DT/(2*(1-NU)*L2); g = L2/3
    sr = k*(-np.log(2/r) - g*(1-4/r**2)); st = k*(1 - np.log(2/r) - g*(1+4/r**2)); sz = NU*(sr+st) - E*AL*T
    return r*((st-NU*(sr+sz))/E + AL*T), sr, st, sz
if __name__ == "__main__":
    rows = []
    for i in range(1, 6):
        d = f"{C}/runs/L{i}"
        if not os.path.exists(d + "/status"): continue
        def pol(A):
            r = np.hypot(A[:, 0], A[:, 1]); c, s = A[:, 0]/r, A[:, 1]/r; X, Y, Z, T = A[:, 7], A[:, 8], A[:, 9], A[:, 10]
            return r, A[:, 4]*c+A[:, 5]*s, X*c*c+Y*s*s+2*T*s*c, X*s*s+Y*c*c-2*T*s*c, Z
        A, F = read(d, "Cell"), read(d, "Face"); F = F[abs(F[:, 2]-A[0, 2]) < 1e-6]; w = A[:, 3]; r, u, sr, st, sz = pol(A); U, R, H, Z = exact(r); rf, uf, _, sf, _ = pol(F); n = (r > 1.13) & (r < 1.87)
        l2 = lambda e, k=slice(None): 100*np.sqrt((e[k]**2*w[k]).sum()/w[k].sum())
        q = dict(mesh=f"L{i}", cells=len(A), ur=l2((u-U)/np.sqrt((U**2*w).sum()/w.sum())), sth_int=l2((st-H)/S0, n), sth=l2((st-H)/S0), sz=l2((sz-Z)/S0))
        for k, sel, R0 in (("sa", rf < 1.0001, 1.), ("sb", rf > 1.96, 2.)): q[k] = sf[sel].mean()/S0; q["e_"+k] = 100*abs((sf-exact(rf)[2])/S0)[sel].mean()
        if rows:
            for k in ("ur", "sth_int", "sth", "sz", "e_sa", "e_sb"): q["p_"+k] = round(float(np.log2(rows[-1][k]/q[k])), 2)
        rows.append(q)
    K = ["mesh", "cells"] + [a+k for k in ("ur", "sth_int", "sth", "sz", "e_sa", "e_sb") for a in ("", "p_")] + ["sa", "sb"]
    with open(C + "/results.csv", "w") as f: w = csv.DictWriter(f, K); w.writeheader(); w.writerows(rows)
    print("exact edge values", exact(np.array([1., 2.]))[2]/S0); print(" ".join("%9s" % k for k in K))
    for q in rows: print(" ".join("%9s" % (("%.4g" % q[k]) if isinstance(q.get(k), float) else q.get(k, "")) for k in K))
