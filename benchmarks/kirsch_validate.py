#!/usr/bin/env python3
"""Validate a plate-with-hole run against the analytic Kirsch solution.

Reads a LOCI `extract -vtk` Volume.vtu with nodal stress fields sldSigma_xx,
sldSigma_yy, sldSigma_xy and compares to the infinite-plate Kirsch field (far-field
uniaxial tension sigma_inf in +x, hole radius a at the origin).

    python3 kirsch_validate.py hole_vtk.0/Volume.vtu [--a 1.0 --sigma 1e6]

Reports the stress-concentration factor Kf = max sigma_theta(r=a)/sigma_inf
(analytic = 3) and the sigma_theta(theta) profile along the hole edge.
"""
import sys, struct, re, argparse
import numpy as np


def read_vtu(path):
    raw = open(path, "rb").read()
    npts = int(re.search(rb"NumberOfPoints='(\d+)'", raw).group(1))
    arr = {}
    for m in re.finditer(rb"<DataArray[^>]*?Name='([^']+)'[^>]*?NumberOfComponents='(\d+)'[^>]*?offset='(\d+)'", raw):
        arr[m.group(1).decode()] = int(m.group(3))
    s = raw.find(b"_", raw.find(b"<AppendedData encoding='raw'>")) + 1
    def blk(off, n):
        b = s + off; (nb,) = struct.unpack("<I", raw[b:b+4])
        return np.frombuffer(raw[b+4:b+4+nb], dtype="<f4")
    pos = blk(arr.get("Position", arr.get("pos", 0)), npts*3).reshape(-1, 3)
    f = {k: blk(arr[k], npts) for k in ("sldSigma_xx", "sldSigma_yy", "sldSigma_xy") if k in arr}
    return pos, f


def kirsch(r, th, a, s):
    a2 = (a/r)**2; a4 = (a/r)**4; c = np.cos(2*th); sn = np.sin(2*th)
    srr = s/2*(1-a2) + s/2*(1-4*a2+3*a4)*c
    stt = s/2*(1+a2) - s/2*(1+3*a4)*c
    srt = -s/2*(1+2*a2-3*a4)*sn
    return srr, stt, srt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vtu"); ap.add_argument("--a", type=float, default=1.0)
    ap.add_argument("--sigma", type=float, default=1e6)
    g = ap.parse_args()
    pos, f = read_vtu(g.vtu)
    if not {"sldSigma_xx", "sldSigma_yy", "sldSigma_xy"} <= set(f):
        sys.exit("VTU missing stress fields (need sldSigma_xx, sldSigma_yy, sldSigma_xy).")
    x, y = pos[:, 0], pos[:, 1]
    r = np.hypot(x, y); th = np.arctan2(y, x)
    sxx, syy, sxy = f["sldSigma_xx"], f["sldSigma_yy"], f["sldSigma_xy"]
    # Cartesian -> polar
    c, sn = np.cos(th), np.sin(th)
    stt = sxx*sn*sn + syy*c*c - 2*sxy*sn*c      # sigma_theta_theta (LOCI)

    # hole-edge ring: nodes with r within [a, 1.06a]
    edge = (r >= g.a*0.999) & (r <= g.a*1.06)
    print("hole-edge nodes: %d   (a=%.3f, sigma_inf=%.3e)" % (edge.sum(), g.a, g.sigma))
    Kf = stt[edge].max()/g.sigma
    print("\nKf = max sigma_theta(r=a) / sigma_inf = %.3f   (analytic infinite plate = 3.000)" % Kf)
    print("min sigma_theta/sigma at edge = %.3f   (analytic at theta=0 = -1.000)" % (stt[edge].min()/g.sigma))

    print("\nsigma_theta near the hole edge vs Kirsch at the radius of each node:")
    print("%-10s %-8s %-14s %-14s %-12s" % ("theta(deg)", "r/a", "LOCI/sigma", "Kirsch/sigma", "difference"))
    ke = kirsch(r[edge], th[edge], g.a, g.sigma)[1]
    order = np.argsort(th[edge]); te = th[edge][order]; re_ = r[edge][order]; se = stt[edge][order]; ke = ke[order]
    for frac in np.linspace(0, 1, 10):
        i = int(frac*(len(te)-1))
        print("%-10.1f %-8.3f %-14.3f %-14.3f %+.3f" % (np.degrees(te[i]), re_[i]/g.a, se[i]/g.sigma, ke[i]/g.sigma, (se[i]-ke[i])/g.sigma))

    # full-field RMS error over the analytic Kirsch sigma_theta (r > a)
    out = r > g.a*1.001
    _, stt_a, _ = kirsch(r[out], th[out], g.a, g.sigma)
    rms = np.sqrt(np.mean((stt[out]-stt_a)**2))/g.sigma
    print("\nfull-field sigma_theta RMS error (r>a) = %.3f%% of sigma_inf" % (100*rms))


if __name__ == "__main__":
    main()
