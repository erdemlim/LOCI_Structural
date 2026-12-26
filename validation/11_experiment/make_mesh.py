"""One eighth of the tensile specimen of Troeger et al. (doi 10.5281/zenodo.11257192), in mm, written in m.
Hole R4, parallel part 20.05 x 3.05 up to |x| = 45, fillet R25 up to the clamp at |x| = 60 (width 30.05).
Origin in the centre of the hole; symmetry on x=0, y=0, z=0.   LEVELS=L1,L2 builds only these."""
import math, os, sys
sys.path.insert(0, os.path.join(os.environ["CASE"], "..", "common"))
from mesh_tools import *
R, H, X2, X3, H3, T = 4., 10.025, 45., 60., 15.025, 1.525; c = R*math.sqrt(.5); ln = geompy.MakeLineTwoPnt
O, A, B, C = point(0, 0), point(R, 0), point(c, c), point(0, R); D, E, F = point(H, 0), point(H, H), point(0, H)
G, I, J, K = point(X2, 0), point(X2, H), point(X3, 0), point(X3, H3)
bottom, diag, left, right, top = ln(A, D), ln(B, E), ln(C, F), ln(D, E), ln(E, F)
b2, r2, t2, b3, r3 = ln(D, G), ln(G, I), ln(E, I), ln(G, J), ln(J, K); fil = geompy.MakeArcCenter(point(X2, H+25.), I, K)
part = geompy.MakePartition([geompy.MakeQuad(geompy.MakeArcCenter(O, A, B), bottom, right, diag), geompy.MakeQuad(geompy.MakeArcCenter(O, B, C), diag, top, left),
                             geompy.MakeQuad(b2, r2, t2, right), geompy.MakeQuad(b3, r3, fil, r2)], [])
def tag(P):
    on = lambda i, v: all(abs(p[i] - v) < 1e-6 for p in P)
    return 1 if on(0, 0) else 2 if on(1, 0) else 4 if on(0, X3) else 5
def spaced(m, e, n, ratio):      # cells grow by ratio away from the hole
    g = edge_group(part, [e]); h = m.Segment(geom=g).NumberOfSegments(n, ratio); s = geompy.SubShapeAll(g, geompy.ShapeType["EDGE"])[0]
    p, q = (geompy.PointCoordinates(geompy.MakeVertexOnCurve(s, t)) for t in (0., 1.))
    if math.hypot(*p[:2]) > math.hypot(*q[:2]): h.SetReversedEdges([geompy.GetSubShapeID(part, s)])
for i in range(1, 5):
    if LEVELS and "L%d" % i not in LEVELS: continue
    k = 2**(i-1); m = smesh.Mesh(part, "L%d" % i); m.Segment().NumberOfSegments(6*k); m.Quadrangle(algo=smeshBuilder.QUADRANGLE)
    for e in (bottom, diag, left): spaced(m, e, 8*k, 2.5)
    for e in (b2, t2): spaced(m, e, 12*k, 2.5)
    for e in (b3, fil): m.Segment(geom=edge_group(part, [e])).NumberOfSegments(5*k)
    assert m.Compute(); export(m, "L%d" % i, T, tag, ["x=0", "y=0", "z=0", "clamp", "free"], layers=2*k, ztags=(3, 5), scale=1e-3)
