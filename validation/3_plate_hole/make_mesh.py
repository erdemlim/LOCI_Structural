"""Quarter plate [0,W]^2 with a hole of radius 1: two mapped blocks split by the diagonal,
clustered towards the hole.  W10_L* is the 10a plate, W40_L* approximates an infinite plate."""
import os, sys
sys.path.insert(0, os.path.join(os.environ["CASE"], "..", "common"))
import math
from mesh_tools import *
c = math.sqrt(0.5); ln = geompy.MakeLineTwoPnt
for W in (10, 40):
    O, A, B, C = point(0, 0), point(1, 0), point(c, c), point(0, 1)
    D, E, F = point(W, 0), point(W, W), point(0, W)
    arc1, arc2 = geompy.MakeArcCenter(O, A, B), geompy.MakeArcCenter(O, B, C)
    bottom, diag, left, right, top = ln(A, D), ln(B, E), ln(C, F), ln(D, E), ln(E, F)
    plate = geompy.MakePartition([geompy.MakeQuad(arc1, bottom, right, diag), geompy.MakeQuad(arc2, diag, top, left)], [])
    radial = [edge_group(plate, [x]) for x in (bottom, diag, left)]
    def tag(P):
        on = lambda i, v: all(abs(p[i] - v) < 1e-6 for p in P)
        return (1 if on(0, 0) else 2 if on(1, 0) else 3 if on(0, W) else 4 if on(1, W) else
                5 if all(abs(math.hypot(p[0], p[1]) - 1) < 1e-5 for p in P) else 0)
    for i in range(1, 5):
        k = 2**(i - 1); m = smesh.Mesh(plate, "W%d_L%d" % (W, i))
        m.Segment().NumberOfSegments(12*k); m.Quadrangle(algo=smeshBuilder.QUADRANGLE)
        for g in radial:
            h = m.Segment(geom=g).NumberOfSegments(int(round(20*k*math.log10(W))), 3.0*W)  # last/first cell = 3W
            e = geompy.SubShapeAll(g, geompy.ShapeType["EDGE"])[0]
            x, y, _ = geompy.PointCoordinates(geompy.MakeVertexOnCurve(e, 0.0))
            if math.hypot(x, y) > 1.5: h.SetReversedEdges([geompy.GetSubShapeID(plate, e)])
        assert m.Compute()
        export(m, "W%d_L%d" % (W, i), 0.1, tag, ["left", "bottom", "right", "top", "hole", "front+back"])
