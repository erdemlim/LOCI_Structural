"""Free thermal expansion: largest errors, relative to alpha dT and to (3 lambda + 2 mu) alpha dT -> expansion.txt"""
import os, sys, numpy as np
C = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [C, C + "/../common"]
from raw import read
from problems import exact, BETA
out = []
for m in ("H1", "H2", "D1", "D2", "T1", "T2"):
    r = [read(f"{C}/runs/expansion_{m}", k) for k in ("Cell", "Face")]
    out.append(m + "  displacement %.1e  stress %.1e" % (max(abs(A[:, 4:7]-exact("expansion")(*A[:, :3].T)[:, :3]).max() for A in r)/1.2e-3, max(abs(A[:, 7:]).max() for A in r)/float(BETA*100)))
open(C + "/expansion.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
