#!/usr/bin/env python3
"""Test the solver against the validated runs of the report (about half a minute).

    python3 test/run_tests.py              all tests with ./solid
    python3 test/run_tests.py --solid F    another executable
    python3 test/run_tests.py --update     rewrite expected.json from the stored runs (validation/*/runs)

Every case is solved and the volume-weighted rms (cells) and area-weighted rms (boundary faces) of the displacement and
stress components are compared with expected.json.  In addition: 2 processes give the same result, and wrong input is refused.
Needs: h5dump, mpirun, numpy.  Exit code 0 = everything passed."""
import argparse, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
T = os.path.dirname(os.path.realpath(__file__)); R = os.path.dirname(T); V = R + "/validation"; sys.path.insert(0, V + "/common")
from raw import read
TOL = 2e-5        # of the largest displacement / stress component; the runs stop at a residual of 1e-8
#        name                          case folder       .vars          mesh      stored run          what it covers
CASES = [("uniaxial, distorted",       "1_uniaxial",      "uniaxial",    "D2",     "D2",               "face gradient, traction, symmetry"),
         ("cantilever",                "2_cantilever",    "cantilever",  "L3",     "L3",               "fixed displacement, bending"),
         ("plate with hole",           "3_plate_hole",    "plate_hole",  "W40_L2", "W40_L2",           "curved boundary, stress extrapolation"),
         ("pressurised ring",          "4_lame_ring",     "lame_ring",   "L3",     "L3",               "pressure"),
         ("3D, hexahedra distorted",   "9_mms_3d",        "waves_mixed", "D2",     "waves_mixed_D2",   "formulas, body force, mixed conditions"),
         ("3D, tetrahedra",            "9_mms_3d",        "waves_mixed", "T2",     "waves_mixed_T2",   "tetrahedra, corner cells"),
         ("3D, hydrostatic",           "9_mms_3d",        "tank",        "H2",     "tank_H2",          "pressure formula"),
         ("3D, temperature",           "9_mms_3d",        "thermal",     "D2",     "thermal_D2",       "thermal stress"),
         ("heated ring",               "10_thermal_ring", "thermal_ring","L3",     "L3",               "thermal stress"),
         ("tensile specimen",          "11_experiment",   "specimen",    "L2",     "L2",               "3D stress concentration")]
BAD = [("misspelled option", 'sldTWall=[0,1.0e6,0]', 'sldTwall=[0,1.0e6,0]', "is missing"), ("wrong formula", '1.0e6', '"2*q"', "unknown name"),
       ("unknown boundary type", 'sldSymmetry', 'sldSymetry', "unknown boundary condition"), ("unknown linear solver", '{', '{ fluidLinearSolver: lsgs', "unknown linear solver"),
       ("temperature without sldAlpha", '{', '{ sldTemperatureField: <T="300+x">', "sldAlpha is 0")]
def rms(run): return [[float(x) for x in np.sqrt((A[:, 3:4]*A[:, 4:]**2).sum(0)/A[:, 3].sum())] for A in (read(run, "Cell"), read(run, "Face"))]
def deviation(a, b):
    a, b = np.array(a), np.array(b); return max(abs(a[:, k]-b[:, k]).max()/abs(b[:, k]).max() for k in (slice(0, 3), slice(3, 9)))
def solve(solid, tmp, name, vars_file, mesh, np_=1):
    d = f"{tmp}/{name}"; os.makedirs(d); v = os.path.basename(vars_file)[:-5]; shutil.copy(vars_file, d); os.symlink(os.path.realpath(mesh), f"{d}/{v}.vog")
    cmd = (["mpirun", "--bind-to", "none", "-np", str(np_)] if np_ > 1 else []) + [solid, v]
    with open(d + "/log", "w") as f: rc = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT, timeout=300, env=dict(os.environ, OMP_NUM_THREADS="1")).returncode
    return d, rc, open(d + "/log", errors="replace").read()
def main():
    p = argparse.ArgumentParser(); p.add_argument("--solid", default=R + "/solid"); p.add_argument("--update", action="store_true"); a = p.parse_args(); solid = os.path.realpath(a.solid)
    if a.update: json.dump({c[0]: rms(f"{V}/{c[1]}/runs/{c[4]}") for c in CASES}, open(T + "/expected.json", "w"), indent=1); print("expected.json written"); return 0
    if not os.path.exists(solid): sys.exit(f"{solid} not found; build it first (make)")
    ref = json.load(open(T + "/expected.json")); tmp = tempfile.mkdtemp(prefix="solid_test_"); failed = []
    def report(ok, name, text):
        if not ok: failed.append(name)
        print(f"{'ok  ' if ok else 'FAIL'}  {name:34s} {text}", flush=True)
    def case(c, n=1):
        try:
            d, rc, log = solve(solid, tmp, f"{c[1]}_{c[4]}_np{n}", f"{V}/{c[1]}/{c[2]}.vars", f"{V}/{c[1]}/meshes/{c[3]}.vog", n)
            if rc: return False, f"solver stopped with code {rc}, see {d}/log"
            e = deviation(rms(d), ref[c[0]]); return e < TOL, f"deviation {e:.1e}, {len(re.findall(r'(?m)^[0-9]+	', log))} iterations; {c[5]}"
        except Exception as x: return False, f"{type(x).__name__}: {x}"
    def bad(b):
        q = f"{tmp}/bad_{b[0].replace(' ', '_')}.vars"; s = open(R + "/cases/tutorial/minimal.vars").read()
        if b[1] not in s: return False, "test input is out of date"
        open(q, "w").write(s.replace(b[1], b[2], 1)); d, rc, log = solve(solid, tmp, "bad_" + b[0].replace(" ", "_"), q, R + "/cases/tutorial/minimal.vog")
        m = re.search(r"INPUT ERROR.*", log); return rc != 0 and b[3] in log, m[0][:100] if m else "was not refused"
    with ThreadPoolExecutor(max(1, min(5, (os.cpu_count() or 2)//2))) as ex:
        jobs = [(c[0], ex.submit(case, c)) for c in CASES] + [(c[0] + ", 2 processes", ex.submit(case, c, 2)) for c in (CASES[4], CASES[5])] + [("refuses: " + b[0], ex.submit(bad, b)) for b in BAD]
        for name, j in jobs: report(*(lambda r: (r[0], name, r[1]))(j.result()))
    print(f"\n{len(jobs)-len(failed)} of {len(jobs)} tests passed" + (f"; logs in {tmp}" if failed else ""))
    if not failed: shutil.rmtree(tmp)
    return 1 if failed else 0
sys.exit(main())
