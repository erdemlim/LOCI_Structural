"""LaTeX tables from validation/*/results.csv -> report/tables/*.tex"""
import os, re, csv
R = os.path.realpath(os.path.dirname(os.path.abspath(__file__)) + "/.."); V = R + "/../validation"
def rows(c): return list(csv.DictReader(open(f"{V}/{c}/results.csv")))
tr = lambda s: s
def num(x, f):
    if x in ("", None): return "--"
    if f == "s": return x.replace("_", r"\_")
    if f == "e":
        m, e = ("%.1e" % float(x)).split("e"); return r"$%s\cdot10^{%d}$" % (tr(m), int(e))
    return "$" + tr(f % float(x)) + "$"
def write(name, head, cols, data, brk=None):
    out = [r"\begin{tabular}{@{}l" + "r"*(len(cols)-1) + r"@{}}\toprule", " & ".join(head) + r" \\\midrule"]
    for i, q in enumerate(data):
        if brk and i and brk(data[i-1], q): out.append(r"\addlinespace")
        out.append(" & ".join(num(q.get(k), f) for k, f in cols) + r" \\")
    open(f"{R}/tables/{name}.tex", "w").write("\n".join(out) + "\n" + r"\bottomrule\end{tabular}" + "\n")
base = [("mesh", "s"), ("cells", "%.0f")]; bh = ["Mesh", "Cells"]
write("uniaxial", bh + [r"$\sig$, cell [\%]", r"$\sig$, face [\%]", r"$\w$, cell [\%]", r"$\w$, face [\%]"], base + [(k, "e") for k in ("cell_s_max_pct", "face_s_max_pct", "cell_u_max_pct", "face_u_max_pct")], rows("1_uniaxial"), lambda a, b: a["mesh"] == "L3")
D = rows("2_cantilever")
write("cantilever", bh + [r"$H/h$", r"$v_L$ [mm]", r"$v_L/v_T$", r"$p$", r"$\sigma_{xx}/\sigma_{\text{beam}}$", "$p$"], base + [("ny", "%.0f"), ("v", "%.5f"), ("tip_timo", "%.5f"), ("p_tip_timo", "%.2f"), ("sx_beam", "%.5f"), ("p_sx_beam", "%.2f")], [dict(q, v=1e3*float(q["tip_m"])) for q in D])
H = rows("3_plate_hole"); 
for q in H: q["err"] = 100*abs(float(q["Kt"])/(3.0858 if q["mesh"][1:3] == "10" else 3.0051)-1)
write("hole", bh + ["hole faces", r"$K_t$", r"dev. [\%]", "$p$", r"$\sigma_{\theta\theta}(0)/\sigma_\infty$"], base + [("nhole", "%.0f"), ("Kt", "%.4f"), ("err", "%.3f"), ("p_Kt", "%.2f"), ("Kmin", "%.4f")], H, lambda a, b: a["mesh"][:3] != b["mesh"][:3])
write("ring", bh + [r"$u_r$", "$p$", r"$\sigma_{\theta\theta}$, int.", "$p$", r"$\sigma_{\theta\theta}$, all", "$p$", r"$\sigma_{\theta\theta}(a)$", "$p$"], base + [x for k in ("ur_l2_pct", "sth_int_pct", "sth_l2_pct", "sth_a_err_pct") for x in ((k, "%.4f"), ("p_"+k, "%.2f"))], rows("4_lame_ring"))
D = [dict(q, mesh={"H": "hexahedra", "D": "distorted", "T": "tetrahedra"}[q["mesh"][0]], fam=q["mesh"][0]) for q in rows("9_mms_3d")]
for p, n in (("waves_mixed", "mms"), ("tank", "tank"), ("thermal", "mms_thermal")):
    write(n, bh + [r"$\w$, cells", "$p$", r"$\sig$, cells", "$p$", r"$\sig$, faces", "$p$"], base + [x for k in ("u", "s", "s_f") for x in ((k, "%.4f"), ("p_"+k, "%.2f"))], [q for q in D if q["problem"] == p], lambda a, b: a["fam"] != b["fam"])
write("thermal_ring", bh + [r"$u_r$", "$p$", r"$\sigma_{\theta\theta}$, int.", "$p$", r"$\sigma_{\theta\theta}$, all", "$p$", r"$\sigma_{\theta\theta}(a)$", "$p$", r"$\sigma_{\theta\theta}(b)$", "$p$"], base + [x for k in ("ur", "sth_int", "sth", "e_sa", "e_sb") for x in ((k, "%.4f"), ("p_"+k, "%.2f"))], rows("10_thermal_ring"))
write("specimen", bh + [r"$u(38,0)$ [$\mu$m]", r"$v(0,9.4)$ [$\mu$m]", r"$K_t$, mid-plane", r"$K_t$, front face"], base + [("u40", "%.3f"), ("v10", "%.3f"), ("kt_mid", "%.3f"), ("kt_front", "%.3f")], rows("11_experiment"))
