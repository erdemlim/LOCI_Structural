"""Two solver checks that have no mesh study -> 6_checks/results.txt
 1. bar under a uniform body force b, nu=0, held at x=0: exact sxx = b(L-x), reaction bL
 2. serial against 4 processes on four cases"""
import os, re, subprocess, sys
import numpy as np
V = os.path.realpath(os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, V + "/common")
from raw import read
O = V + "/6_checks"; out = []
def start(tag, case, lv, edit=lambda t: t, np_=1):
    d = f"{O}/runs/{tag}"; subprocess.run(["rm", "-rf", d]); os.makedirs(d); v = next(f for f in os.listdir(f"{V}/{case}") if f.endswith(".vars"))
    open(f"{d}/{v}", "w").write(edit(open(f"{V}/{case}/{v}").read())); os.symlink(f"../../../{case}/meshes/{lv}.vog", f"{d}/{v[:-5]}.vog")
    return d, subprocess.Popen((f"mpirun -np {np_} " if np_ > 1 else "") + f"{V}/../solid {v[:-5]} > log 2>&1", shell=True, cwd=d, env=dict(os.environ, OMP_NUM_THREADS="1"))
def say(s): print(s, flush=True); out.append(s)
def body(t):
    t = t.replace("[1.0e6,0,0]", "[0,0,0]").replace("epsilon:", "sldBodyForceX: 1.0e6\nepsilon:"); return re.sub(r"sldNu:.*", "sldNu: 0.0", t)
J = [(l, start("body_"+l, "1_uniaxial", l, body)) for l in ("L1", "L2", "L3")]
Q = [(c, l, [start(f"par_{c}_{l}_np{n}", c, l, np_=n) for n in (1, 4)]) for c, l in (("1_uniaxial", "D2"), ("2_cantilever", "L3"), ("3_plate_hole", "W40_L2"), ("4_lame_ring", "L3"))]
say("body force: max |sxx - b(L-x)|/bL, at cells and at the wall")
for l, (d, p) in J:
    p.wait(); C, F = read(d, "Cell"), read(d, "Face"); w = F[:, 0] < 1e-9; h = C[:, 0].min(); inn = (C[:, 0] > 1.5*h) & (C[:, 0] < 1-1.5*h)
    e = abs(C[:, 7]/1e6-(1-C[:, 0])); say(f"  {l}: interior cells {e[inn].max():.1e}  end cells {e[~inn].max():.3e}  wall {abs(F[w, 7]/1e6-1).max():.1e}")
say("serial / 4 processes: max difference relative to the field maximum (u, stress)")
for c, l, r in Q:
    [p.wait() for _, p in r]; A, B = ((lambda M: M[np.lexsort(M[:, :3].round(7).T)])(read(d, "Cell")) for d, _ in r)
    say(f"  {c} {l}: {abs(A[:, 4:7]-B[:, 4:7]).max()/abs(A[:, 4:7]).max():.1e}  {abs(A[:, 7:]-B[:, 7:]).max()/abs(A[:, 7:]).max():.1e}")
open(O + "/results.txt", "w").write("\n".join(out) + "\n")
