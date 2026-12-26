"""Exact 3D solutions, the loads that belong to them, and the .vars files (python3 9_mms_3d/problems.py writes *.vars).

waves  Manufactured solution.  Three plane waves, chosen so that all displacement and stress components vary in all
       directions; body force f = -div sigma derived with sympy.
         waves_disp.vars   displacement given on the whole surface
         waves_mixed.vars  displacement, traction and mixed conditions
tank   Block under hydrostatic pressure p = rho g (H-y): sigma = -p I, f = (0, -rho g, 0).
         tank.vars         sldPressure and sldMixed with formulas, sldSymmetry
thermal    The displacement of waves with T - TRef = 2 cos(x+2y-z) K; loads derived with the thermal stress.
expansion  Free expansion under a uniform temperature: w = alpha dT (x,y,z), no stress."""
import os
import numpy as np, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); E, NU = 210e9, .3
x, y, z = X = sp.symbols("x y z"); nu = sp.Rational(3, 10); mu = E/2/(1+nu); lam = E*nu/(1+nu)/(1-2*nu)
ALPHA = 1.2e-5; TREF = 293.15; BETA = (3*lam+2*mu)*ALPHA
def fields(w, dT=0):
    G = sp.Matrix(3, 3, lambda i, j: sp.diff(w[i], X[j])); S = mu*(G+G.T) + (lam*G.trace() - BETA*dT)*sp.eye(3)
    f = [-sum(sp.diff(S[i, j], X[j]) for j in range(3)) for i in range(3)]; return S, f
A = sp.Float(1e-5); RG, H0 = sp.Float(1e6), 2     # tank: rho g = 1e6 N/m^3, free surface at y = 2
k = (1-2*nu)/E*RG
W = {"waves": [A*sp.sin(2*x+y-z), A*sp.cos(x-2*y+z), A*sp.sin(x+y+2*z+sp.Rational(1, 2))],
     "tank": [-k*(H0-y)*x, -k*(H0*y-y**2/2)-k*(x**2+z**2)/2, -k*(H0-y)*z]}
W["thermal"] = W["waves"]; W["expansion"] = [sp.Float(ALPHA*100)*c for c in X]   # free expansion, T - TRef = 100 K
DT = {"thermal": 2*sp.cos(x+2*y-z), "expansion": sp.Integer(100)}
SOL = {n: (w, *fields(w, DT.get(n, 0))) for n, w in W.items()}
def text(e): return str(sp.expand(e).evalf(17)).replace("**", "^")
def exact(name):
    """function of (x,y,z) arrays -> columns u v w sxx syy szz sxy sxz syz"""
    w, S, _ = SOL[name]; q = list(w) + [S[0, 0], S[1, 1], S[2, 2], S[0, 1], S[0, 2], S[1, 2]]; g = [sp.lambdify(X, e, "numpy") for e in q]
    return lambda a, b, c: np.column_stack([np.broadcast_to(h(a, b, c), a.shape).astype(float) for h in g])
def trac(S, face):   # face 1..6 = x=0, x=1, y=0, y=1, z=0, z=1
    a, s = (face-1)//2, (face-1) % 2; return [text((2*s-1)*S[i, a].subs(X[a], s)) for i in range(3)]
def on(w, face): return [text(e.subs(X[(face-1)//2], (face-1) % 2)) for e in w]
q = lambda v: "[" + ",".join('"%s"' % t for t in v) + "]"
def write(name, sol, bc, body):
    heat = f'sldAlpha: {ALPHA}\nsldTRef: {TREF}\nsldTemperatureField: <T="{TREF} + {text(DT[sol])}">\n' if sol in DT else ""
    f = SOL[sol][2]; b = ",\n                     ".join('f%s="%s"' % (c, text(e)) for c, e in zip("xyz", f)) if body else ""
    open(f"{HERE}/{name}.vars", "w").write(f"// Written by problems.py; exact solution '{sol}'\n{{\nboundary_conditions: <\n   " + ",\n   ".join(f"BC_{i+1} = {t}" for i, t in enumerate(bc)) + "\n>\n\nsldE:  210.0e9\nsldNu: 0.3\n"
        + (f"sldBodyForceField: <{b}>\n" if body else "sldBodyForceY: -1.0e6\n" if sol == "tank" else "") + heat + "\nsldURelax: 1.0\nepsilon: 1e-8\nstop_iter: 2000\n\nprint_freq:  1\nplot_freq:   100000\nplot_modulo: 1\n}\n")
if __name__ == "__main__":
    w, S, f = SOL["waves"]; D = lambda i: f"sldFixedDisp(sldDispWall={q(on(w, i))})"; T = lambda i: f"sldTraction(sldTWall={q(trac(S, i))})"
    def M(i, fix):   # sldMixed: components in fix prescribed, the others carry the exact traction
        return "sldMixed(" + ", ".join(f'sldFix{"UVW"[c]}="{on(w, i)[c]}"' for c in fix) + f", sldTWall={q(trac(S, i))})"
    write("waves_disp", "waves", [D(i) for i in range(1, 7)], True)
    write("waves_mixed", "waves", [D(1), T(2), M(3, (0,)), T(4), M(5, (1, 2)), T(6)], True)
    w, S, f = SOL["thermal"]; write("thermal", "thermal", [D(1), T(2), M(3, (0,)), T(4), M(5, (1, 2)), T(6)], True)
    write("expansion", "expansion", ["sldSymmetry", "sldTraction(sldTWall=[0,0,0])"]*3, False)
    w, S, f = SOL["tank"]; assert [sp.simplify(e) for e in f][0] == 0 and abs(f[1]+RG) < 1e-3; p = lambda i: 'sldPressure(sldPWall="%s")' % text(-S[0, 0].subs(X[(i-1)//2], (i-1) % 2))
    write("tank", "tank", ["sldSymmetry", p(2), f'sldMixed(sldFixV="{on(w, 3)[1]}")', p(4), "sldSymmetry", p(6)], False)
