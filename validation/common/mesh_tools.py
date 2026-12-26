"""Shared Salome (GEOM+SMESH) helpers: 2D quad mesh -> one-cell slab -> .ugrid + .med"""
import os
import salome
salome.salome_init()
from salome.geom import geomBuilder
from salome.smesh import smeshBuilder
import SMESH
geompy = geomBuilder.New(); smesh = smeshBuilder.New()
OUT = os.path.join(os.environ["CASE"], "meshes")
LEVELS = os.environ.get("LEVELS", "").split(",") if os.environ.get("LEVELS") else None

def point(x, y): return geompy.MakeVertex(x, y, 0)
def edge_group(shape, edges):
    g = geompy.CreateGroup(shape, geompy.ShapeType["EDGE"])
    geompy.UnionList(g, [geompy.GetInPlace(shape, e) for e in edges]); return g

def export(mesh, name, dz, tag, names, layers=1, ztags=None, scale=1.):
    """Extrude by dz in the given number of layers; tag(points) returns 1..len(names); the last name is front+back
    unless ztags = (tag at z=0, tag at z=dz) is given.  The .ugrid coordinates are multiplied by scale."""
    mesh.ExtrusionSweepObject(mesh, smesh.MakeDirStruct(0, 0, dz/layers), layers, False)
    mesh.RenumberNodes(); mesh.RenumberElements()
    ids = mesh.GetNodesId(); num = {n: i + 1 for i, n in enumerate(ids)}
    xyz = [mesh.GetNodeXYZ(n) for n in ids]
    def vol(h):
        a, b, d, e = (xyz[h[i] - 1] for i in (0, 1, 3, 4))
        u, v, w = ([p[i] - a[i] for i in range(3)] for p in (b, d, e))
        return (u[1]*v[2]-u[2]*v[1])*w[0] + (u[2]*v[0]-u[0]*v[2])*w[1] + (u[0]*v[1]-u[1]*v[0])*w[2]
    hexa = [[num[n] for n in mesh.GetElemNodes(e)] for e in mesh.GetElementsByType(SMESH.VOLUME)]
    hexa = [h if vol(h) > 0 else h[4:] + h[:4] for h in hexa]
    seen = {}
    for h in hexa:
        for f in ((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)):
            q = [h[i] for i in f]; seen.setdefault(tuple(sorted(q)), []).append(q)
    quads = [v[0] for v in seen.values() if len(v) == 1]; tags = []
    for q in quads:
        P = [xyz[n - 1] for n in q]
        flat = all(abs(p[2] - P[0][2]) < 1e-9 for p in P)
        t = tag(P) if not flat else len(names) if ztags is None else ztags[0 if abs(P[0][2]) < 1e-9 else 1]
        assert t, "untagged boundary face"
        tags.append(t)
    base = os.path.join(OUT, name)
    with open(base + ".ugrid", "w") as f:
        f.write("%d 0 %d 0 0 0 %d\n" % (len(xyz), len(quads), len(hexa)))
        for p in xyz: f.write("%.16g %.16g %.16g\n" % tuple(scale*c for c in p))
        for q in quads: f.write("%d %d %d %d\n" % tuple(q))
        for t in tags: f.write("%d\n" % t)
        for h in hexa: f.write("%d %d %d %d %d %d %d %d\n" % tuple(h))
    mesh.ExportMED(base + ".med")
    print("%-12s cells=%6d  faces: %s" % (name, len(hexa), "  ".join("BC_%d %s=%d" % (i+1, n, tags.count(i+1)) for i, n in enumerate(names))), flush=True)
