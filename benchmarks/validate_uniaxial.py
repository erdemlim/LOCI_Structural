#!/usr/bin/env python3
"""Validate a uniaxial-tension run against the exact plane-strain analytic field.

Reads a LOCI `extract -vtk` Volume.vtu (appended raw Float32, nodal cell2node
fields sldUDisp/sldVDisp) and compares the centreline u(x) to  u = exx * x.

Usage:
    python3 validate_uniaxial.py bar_uniaxial_vtk.0/Volume.vtu \
            [--E 210e9 --nu 0.3 --sigma 1e6]

The analytic field assumes a roller-uniaxial setup (clean uniform strain).
For a clamped bar expect a few-% deficit near the wall (Saint-Venant layer).
"""
import sys, struct, argparse, re
import numpy as np


def read_vtu(path):
    raw = open(path, "rb").read()
    # number of points
    npts = int(re.search(rb"NumberOfPoints='(\d+)'", raw).group(1))
    # map DataArray name -> (offset, ncomp)
    arrays = {}
    for m in re.finditer(rb"<DataArray[^>]*?Name='([^']+)'[^>]*?NumberOfComponents='(\d+)'[^>]*?offset='(\d+)'", raw):
        arrays[m.group(1).decode()] = (int(m.group(3)), int(m.group(2)))
    start = raw.find(b"_", raw.find(b"<AppendedData encoding='raw'>")) + 1

    def block(off, n):
        b = start + off
        (nbytes,) = struct.unpack("<I", raw[b:b + 4])
        return np.frombuffer(raw[b + 4:b + 4 + nbytes], dtype="<f4")

    pos_off = arrays.get("Position", arrays.get("pos", (0, 3)))[0]
    pos = block(pos_off, npts * 3).reshape(-1, 3)
    u = block(arrays["sldUDisp"][0], npts)
    v = block(arrays["sldVDisp"][0], npts) if "sldVDisp" in arrays else None
    return pos, u, v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vtu")
    ap.add_argument("--E", type=float, default=210e9)
    ap.add_argument("--nu", type=float, default=0.3)
    ap.add_argument("--sigma", type=float, default=1e6)
    a = ap.parse_args()

    pos, u, v = read_vtu(a.vtu)
    x, y = pos[:, 0], pos[:, 1]
    exx = (1 - a.nu**2) * a.sigma / a.E
    eyy = -a.nu * (1 + a.nu) * a.sigma / a.E

    ymid = 0.5 * (y.min() + y.max())
    sel = np.abs(y - ymid) < 1e-6 * max(1.0, y.max())
    xs, us = x[sel], u[sel]
    o = np.argsort(xs); xs, us = xs[o], us[o]

    ua = exx * xs
    nz = xs > 1e-12
    relerr = np.abs(us[nz] - ua[nz]) / np.abs(ua[nz])
    slope = np.polyfit(xs, us, 1)[0]

    print(f"analytic: exx={exx:.4e}  eyy={eyy:.4e}  sigma_zz={a.nu*a.sigma:.3e}")
    print(f"centreline slope = {slope:.4e}   (analytic exx = {exx:.4e}, ratio {slope/exx:.4f})")
    print(f"tip u(x={xs[-1]:.3f}) = {us[-1]:.4e}   analytic = {exx*xs[-1]:.4e}"
          f"   rel.err = {100*(us[-1]-exx*xs[-1])/(exx*xs[-1]):+.2f}%")
    print(f"centreline max rel.err = {100*relerr.max():.2f}%   mean = {100*relerr.mean():.2f}%")
    if v is not None:
        print(f"sldVDisp range = [{v.min():.3e}, {v.max():.3e}]   (analytic |eyy|*H/2 = {abs(eyy)*(y.max()-ymid):.3e})")


if __name__ == "__main__":
    main()
