"""Cell and boundary-face values written by the solver (output/sldCell_val.*, sldFace_val.*), no nodal averaging."""
import glob, re, subprocess
import numpy as np
def read(run, kind):
    """kind = 'Cell' or 'Face' -> array (n, 13): x y z size u v w sxx syy szz sxy sxz syz"""
    f = glob.glob(f"{run}/output/sld{kind}_val.*"); assert len(f) == 1, (run, kind, f)
    # h5dump cannot write array types in binary, so go through text
    t = subprocess.run(["h5dump", "-d", f"/sld{kind}/data", "-y", "-w", "0", "-m", "%.12g", f[0]], check=True, capture_output=True, text=True).stdout
    return np.array([r.split(",") for r in re.findall(r"\[ ([^\]]*) \]", t.split("DATA {")[1])], float).reshape(-1, 13)
