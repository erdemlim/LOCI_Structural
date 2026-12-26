"""Table 'where each equation of the report is in the code' in MODULES.md, with the numbers of report/main.aux.
Run after compiling the report.  Stops if a label or a name in the code no longer exists.   (python3 report/scripts/module_equations.py)"""
import os, re
R = os.path.realpath(os.path.dirname(os.path.abspath(__file__)) + "/../.."); num = dict(re.findall(r"\\newlabel\{(eq:\w+|sec:\w+)\}\{\{([\w.]+)\}", open(R + "/report/main.aux").read()))
#     labels                      content                                                                file                      name to look for in the file
T = [("lame",                    "Lame constants from E and nu",                                        "varFileInputs.loci",     "sldLambda"),
     ("thermal",                 "thermal stress beta (T - T0)",                                        "varFileInputs.loci",     "sldThermF"),
     ("discrete",                "force balance of a cell",                                             "displacement.loci",      "sldB"),
     ("lsq",                     "gradient at the cell centre (least squares)",                         "Loci, `gradv3d`",        None),
     ("facegrad",                "gradient on an interior face",                                        "gradient.loci",          "sldGradF"),
     ("split",                   "implicit and explicit part, S = E + T",                               "geom.loci",              "Ef"),
     ("af",                      "implicit coefficient of a face",                                      "displacement.loci",      "sldFluxFf"),
     ("alg rhs",                 "matrix and right-hand side",                                          "displacement.loci",      "sldSumFluxCf"),
     ("c jump",                  "traction and displacement jump on a boundary face",                   "include/sldBoundary.h",  "setTangential"),
     ("qtrac",                   "normal derivative from a traction",                                   "include/sldBoundary.h",  "fromTraction"),
     ("qfix qn",                 "normal derivative, fixed and mixed components",                       "include/sldBoundary.h",  "prescribed"),
     ("tbtherm",                 "traction boundary with temperature",                                  "traction.loci",          "sldThermF"),
     ("sym symwf",               "symmetry plane",                                                      "symmetryBC.loci",        "symmetry"),
     ("extrap",                  "gradient extrapolated to the boundary face",                          "gradient.loci",          "sldBndGrad"),
     ("corr",                    "correction form: linear systems",                                     "displacement.loci",      "sldUInt_B"),
     ("corr",                    "correction form: force imbalance R",                                  "convergenceCheck.loci",  "sldMomImbalance"),
     ("aa aaupd",                "Anderson acceleration",                                               "update.loci",            "sldAAGam"),
     ("hooke thermal",           "stress in the cells and on the boundary faces",                       "stress.loci",            "sldSigmaF"),
     ("vm",                      "von Mises stress",                                                    "stress.loci",            "sldSigma_vm")]
out = ["## Where each equation is", "", "Equation numbers of `report/main.pdf`; written by `report/scripts/module_equations.py`.", "", "| Equation | Content | File | Name in the code |", "|---|---|---|---|"]
for l, t, f, n in T:
    if n: assert re.search(r"\b" + n + r"\b", open(f"{R}/{f}").read()), (f, n)
    out.append("| %s | %s | %s | %s |" % (", ".join("(%s)" % num["eq:" + q] for q in l.split()), t, f"`{f}`" if n else f, f"`{n}`" if n else "-"))
p = R + "/MODULES.md"; s = open(p).read(); a, b = "<!-- equations -->\n", "\n<!-- /equations -->\n"; body = a + "\n".join(out) + b
s = s[:s.index(a)] + body + s[s.index(b) + len(b):] if a in s else s.replace("## Boundary conditions\n", body + "\n## Boundary conditions\n", 1); open(p, "w").write(s); print(len(T), "rows")
