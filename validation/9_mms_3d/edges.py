"""Boundary-face stress error on regular hexahedra by distance from the cube edges -> edges.txt"""
import os, sys, numpy as np
C = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [C, C + "/../common"]
from raw import read
from problems import exact
W = np.sqrt([1, 1, 1, 2, 2, 2]); out = ["relative L2 error [%] on H3 and order H2-H3: face rows 1 and 2 from a cube edge | distance > 0.2"]
for p, s in (("waves_disp", "waves"), ("waves_mixed", "waves"), ("tank", "tank")):
    q = []
    for m, n in (("H2", 16), ("H3", 32)):
        F = read(f"{C}/runs/{p}_{m}", "Face"); B = exact(s)(*F[:, :3].T)[:, 3:]*W; e = F[:, 7:]*W - B; X = np.sort(np.minimum(F[:, :3], 1-F[:, :3]), axis=1)[:, 1]
        q.append([100*np.sqrt((e[k]**2).sum()/(B[k]**2).sum()) for k in (X*n < 1, (X*n > 1) & (X*n < 2), X > .2)])
    out.append(p + "  " + " | ".join("%.4f p=%.2f" % (b, np.log2(a/b)) for a, b in zip(*q)))
open(C + "/edges.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
