"""Unit cube.  H*: n^3 regular hexahedra, D*: the same with randomly moved interior nodes, T*: tetrahedra (NETGEN).
Level i has n = 8, 16, 32, 64 cells per edge (H), 8, 16, 32 (D), 4, 8, 16, 32 (T, edge length 1/n).
BC_1..BC_6 = x=0, x=1, y=0, y=1, z=0, z=1.   LEVELS=H1,T2 builds only these."""
import os, random, sys
sys.path.insert(0, os.path.join(os.environ["CASE"], "..", "common"))
from mesh_tools import *
box = geompy.MakeBoxDXDYDZ(1, 1, 1)
HEXF = ((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)); TETF = ((0,2,1),(0,1,3),(1,2,3),(0,3,2))
def vol(p, i):
    a = p[i[0]]; u, v, w = ([p[k][j] - a[j] for j in range(3)] for k in i[1:])
    return (u[1]*v[2]-u[2]*v[1])*w[0] + (u[2]*v[0]-u[0]*v[2])*w[1] + (u[0]*v[1]-u[1]*v[0])*w[2]
def write(m, name):
    ids = m.GetNodesId(); num = {n: i for i, n in enumerate(ids)}; X = [m.GetNodeXYZ(n) for n in ids]; H, T = [], []
    for e in m.GetElementsByType(SMESH.VOLUME):
        c = [num[n] for n in m.GetElemNodes(e)]
        if len(c) == 8: H.append(c if vol(X, (c[0], c[1], c[3], c[4])) > 0 else c[4:] + c[:4])
        else: T.append(c if vol(X, c) > 0 else [c[0], c[2], c[1], c[3]])
    seen = {}
    for C, F in ((H, HEXF), (T, TETF)):
        for c in C:
            for f in F: q = [c[i] for i in f]; k = tuple(sorted(q)); seen[k] = None if k in seen else q
    B = [q for q in seen.values() if q]
    def tag(q):
        for a in range(3):
            for b in (0, 1):
                if all(abs(X[i][a] - b) < 1e-9 for i in q): return 2*a + b + 1
        raise RuntimeError("untagged boundary face")
    tri, quad = [q for q in B if len(q) == 3], [q for q in B if len(q) == 4]
    with open(os.path.join(OUT, name + ".ugrid"), "w") as f:
        f.write("%d %d %d %d 0 0 %d\n" % (len(X), len(tri), len(quad), len(T), len(H)))
        for p in X: f.write("%.16g %.16g %.16g\n" % tuple(p))
        for q in tri + quad: f.write(" ".join(str(i + 1) for i in q) + "\n")
        for q in tri + quad: f.write("%d\n" % tag(q))
        for c in T + H: f.write(" ".join(str(i + 1) for i in c) + "\n")
    m.ExportMED(os.path.join(OUT, name + ".med")); print("%s cells=%d boundary faces=%d" % (name, len(T) + len(H), len(B)), flush=True)
def hexa(name, n, distort=0.):
    m = smesh.Mesh(box, name); m.Segment().NumberOfSegments(n); m.Quadrangle(); m.Hexahedron(); assert m.Compute(); r = random.Random(1)
    if distort:
        for i in m.GetNodesId():
            p = m.GetNodeXYZ(i)
            if all(1e-9 < c < 1 - 1e-9 for c in p): m.MoveNode(i, *[c + distort/n*r.uniform(-1, 1) for c in p])
    write(m, name)
def tets(name, n):
    m = smesh.Mesh(box, name); a = m.Tetrahedron(algo=smeshBuilder.NETGEN_1D2D3D); p = a.Parameters()
    p.SetMaxSize(1./n); p.SetMinSize(.5/n); p.SetSecondOrder(0); p.SetOptimize(1); p.SetFineness(2); assert m.Compute(); write(m, name)
J = {"H%d" % (i+1): (hexa, 8*2**i) for i in range(4)}
J.update({"D%d" % (i+1): (hexa, 8*2**i, .2) for i in range(3)}); J.update({"T%d" % (i+1): (tets, 4*2**i) for i in range(4)})
for k, a in J.items():
    if not LEVELS or k in LEVELS: a[0](k, *a[1:])
