"""Errors against the exact 3D solutions -> results.csv   (python3 9_mms_3d/analyse.py)
Relative volume- (cells) or area-weighted (boundary faces) L2 errors in %; stress norm over all six components.
u, s: all cells; s_int: cells more than 1.5h from the surface; u_f, s_f: boundary faces; s_f_int: those more than 1.5h from the cube edges."""
import csv, os, sys
import numpy as np
C = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [C, C + "/../common"]
from raw import read
from problems import exact
SOLN = {"waves_disp": "waves", "waves_mixed": "waves", "tank": "tank", "thermal": "thermal"}; W = np.array([1, 1, 1, 2, 2, 2.])   # shear counts twice
def rel(e, q, w): return 100*np.sqrt((w*(e**2).sum(1)).sum()/(w*(q**2).sum(1)).sum())
def load(d): return d, read(d, "Cell"), read(d, "Face")
import glob, multiprocessing
with multiprocessing.Pool(6) as pool: DATA = {d: (A, F) for d, A, F in pool.imap_unordered(load, [os.path.dirname(p) for p in glob.glob(C + "/runs/*_[HDT][1-4]/status")])}
rows = []
for p, s in SOLN.items():
    ex = exact(s)
    for fam in "HDT":
        prev = None
        for i in range(1, int(os.environ.get("MAXLEVEL", 4))+1):
            d = f"{C}/runs/{p}_{fam}{i}"
            if not os.path.exists(d + "/status"): continue
            st = open(d + "/status").read().split(); A, F = DATA[d]; Q, B = ex(*A[:, :3].T), ex(*F[:, :3].T); r = np.sqrt(W)
            h = len(A)**(-1/3); mid = (np.minimum(F[:, :3], 1-F[:, :3]) > 1.5*h).sum(1) == 2; inn = (abs(A[:, :3]-.5) < .5-1.5*h).all(1)
            q = dict(problem=p, mesh=f"{fam}{i}", cells=len(A), iters=int(st[1]), ok=st[0] == "0" and max(map(float, st[4:7])) < 1e-8,
                     u=rel(A[:, 4:7]-Q[:, :3], Q[:, :3], A[:, 3]), s=rel((A[:, 7:]-Q[:, 3:])*r, Q[:, 3:]*r, A[:, 3]), s_int=rel(((A[:, 7:]-Q[:, 3:])*r)[inn], (Q[:, 3:]*r)[inn], A[inn, 3]),
                     u_f=rel(F[:, 4:7]-B[:, :3], B[:, :3], F[:, 3]), s_f=rel((F[:, 7:]-B[:, 3:])*r, B[:, 3:]*r, F[:, 3]),
                     s_f_int=rel(((F[:, 7:]-B[:, 3:])*r)[mid], (B[:, 3:]*r)[mid], F[mid, 3]))
            if prev:
                x = np.log(q["cells"]/prev["cells"])/3
                for k in ("u", "s", "s_int", "u_f", "s_f", "s_f_int"): q["p_"+k] = round(float(np.log(prev[k]/q[k])/x), 2)
            rows.append(q); prev = q
K = ["problem", "mesh", "cells", "iters", "ok"] + [a+k for k in ("u", "s", "s_int", "u_f", "s_f", "s_f_int") for a in ("", "p_")]
with open(C + "/results.csv", "w") as f: w = csv.DictWriter(f, K); w.writeheader(); w.writerows(rows)
print(" ".join("%11s" % k for k in K))
for q in rows: print(" ".join("%11s" % (("%.4g" % q[k]) if isinstance(q.get(k), float) else q.get(k, "")) for k in K))
