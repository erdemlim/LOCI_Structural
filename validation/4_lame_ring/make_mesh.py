"""Quarter ring a=1, b=2, uniform polar mesh."""
import os, sys
sys.path.insert(0, os.path.join(os.environ["CASE"], "..", "common"))
import math
from mesh_tools import *
O, A, B, C, D = point(0, 0), point(1, 0), point(2, 0), point(0, 2), point(0, 1)
e = [geompy.MakeLineTwoPnt(A, B), geompy.MakeArcCenter(O, B, C), geompy.MakeLineTwoPnt(C, D), geompy.MakeArcCenter(O, D, A)]
ring = geompy.MakeFaceWires([geompy.MakeWire(e)], True)
def tag(P):
    if all(abs(p[1]) < 1e-9 for p in P): return 3
    if all(abs(p[0]) < 1e-9 for p in P): return 4
    r = [math.hypot(p[0], p[1]) for p in P]
    return 1 if max(r) < 1 + 1e-6 else 2 if min(r) > 2 - 1e-6 else 0
for i in range(1, 6):
    n = 2**(i - 1); m = smesh.Mesh(ring, "L%d" % i); m.Quadrangle(algo=smeshBuilder.QUADRANGLE)
    m.Segment(geom=edge_group(ring, [e[0], e[2]])).NumberOfSegments(8*n)
    m.Segment(geom=edge_group(ring, [e[1], e[3]])).NumberOfSegments(12*n)
    assert m.Compute()
    export(m, "L%d" % i, 0.05, tag, ["inner", "outer", "bottom", "left", "front+back"])
