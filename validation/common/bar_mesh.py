"""Rectangle [0,L]x[0,H], nx x ny quads.  distort>0 moves interior nodes randomly (fraction of the cell size)."""
import random
from mesh_tools import *
def bar(name, L, H, nx, ny, dz, distort=0.0):
    a, b, c, d = point(0, 0), point(L, 0), point(L, H), point(0, H); ln = geompy.MakeLineTwoPnt
    e = [ln(a, b), ln(b, c), ln(c, d), ln(d, a)]
    plate = geompy.MakeFaceWires([geompy.MakeWire(e)], True)
    m = smesh.Mesh(plate, name); m.Quadrangle(algo=smeshBuilder.QUADRANGLE)
    m.Segment(geom=edge_group(plate, [e[0], e[2]])).NumberOfSegments(nx)
    m.Segment(geom=edge_group(plate, [e[1], e[3]])).NumberOfSegments(ny)
    assert m.Compute()
    rnd = random.Random(1)
    if distort:
        for n in m.GetNodesId():
            x, y, z = m.GetNodeXYZ(n)
            if 1e-9 < x < L - 1e-9 and 1e-9 < y < H - 1e-9:
                m.MoveNode(n, x + distort*L/nx*rnd.uniform(-1, 1), y + distort*H/ny*rnd.uniform(-1, 1), z)
    on = lambda P, i, v: all(abs(p[i] - v) < 1e-9 for p in P)
    tag = lambda P: 1 if on(P, 0, 0) else 2 if on(P, 0, L) else 3 if on(P, 1, 0) else 4 if on(P, 1, H) else 0
    export(m, name, dz, tag, ["left", "right", "bottom", "top", "front+back"])
