# Development log

What was done on the structural solver on 25-26 December 2026, which errors came up, what caused them and how they
were solved.  Equations: `report/main.pdf`.  The same work told step by step with its equations:
`journal/journal.pdf`.  Files and settings: `MODULES.md`.  Runs: `RUNS.md`.
Earlier trial runs are in `validation/8_development/` of the development folder `FVM_structural`.

**Contents:** [1 Timeline](#1-timeline) · [2 Errors in the solver](#2-errors-in-the-solver) ·
[3 Convergence](#3-convergence) · [4 Wrong diagnoses](#4-wrong-diagnoses) ·
[5 Cases, scripts and tools](#5-cases-scripts-and-tools) · [6 Still open](#6-still-open) · [7 Lessons](#7-lessons)

## 1 Timeline

| Commit | Date | Work |
|---|---|---|
| `a030d4a` | 13 June | Starting point: segregated solver after Demirdzic and Muzaferija (1994) |
| `893bb77` | 25 Dec | Traction boundary corrected; Anderson acceleration; body force; 3D von Mises stress; scripts repaired |
| `00cffe5` | 25 Dec | `sldPressure` and `sldMixed` |
| `9a0929f` | 26 Dec | Exact on distorted meshes; second-order boundary stress; PETSc as default; `MODULES.md`, tutorial |
| `b716d4f` | 26 Dec | Four verification cases on 24 Salome meshes; LaTeX report |
| `87ef576` | 26 Dec | Stored runs organised and indexed |
| `7dce121` | 26 Dec | Formulas in boundary conditions and body force; 3D manufactured solution; corner cells corrected |
| `c6b8fcd` | 26 Dec | Thermal stress; comparison with a measured steel specimen |
| `b633fd5` | 26 Dec | Separate package with a one-command test; tag `v1.0-segregated` |
| `34317bb` | 26 Dec | Report: more derivation steps and 14 more figures |

## 2 Errors in the solver

| | Error | Effect | Section |
|---|---|---|---|
| E1 | Displacement on traction boundaries copied from the cell | cantilever 3 times too stiff | [2.1](#21-e1-displacement-on-traction-boundaries) |
| E2 | Tangential offset missing in the symmetry condition | 9 % shear stress error on distorted meshes | [2.2](#22-e2-and-e3-two-errors-on-distorted-meshes) |
| E3 | Face gradient wrong on non-orthogonal faces | hidden behind E2 | [2.2](#22-e2-and-e3-two-errors-on-distorted-meshes) |
| E4 | Boundary stress only first order | edge stress and Kt converge slowly | [2.3](#23-e4-boundary-stress-only-first-order) |
| E5 | Corner tetrahedra unstable under traction | no convergence | [2.4](#24-e5-corner-tetrahedra) |
| E6 | Shear terms missing in von Mises | wrong in 3D | [2.5](#25-smaller-errors) |
| E7 | Body force could not be read | case does not start | [2.5](#25-smaller-errors) |
| E8 | Wrong input accepted silently | a different problem is solved | [2.5](#25-smaller-errors) |

### 2.1 E1: displacement on traction boundaries

- **Symptom.** Uniaxial tension, which must be uniform, had stress errors up to 24 %.  The cantilever deflected 0.332 of the
  Timoshenko value.  A run converged to about 1e-9 gave the same, so it was not an iteration error.
- **Cause.** `traction.loci` set `w_f = w_C`.  The force entered the balance correctly, but the cell gradient also uses
  `w_f`.  In boundary cells this spoiled the gradient, and with it the transpose term, the dilatation and the stress.
- **Solution.** Compute `w_f` from the traction law.  With `grad w = G_t + q (x) n` and `d = x_f - x_C`:

  ```
  t   = mu q + (mu + lambda)(q.n) n + mu G_t^T.n + lambda tr(G_t) n     ->  q
  w_f = w_C + G_t.d + (d.n) q
  ```

  The cell gradient depends on `w_f` itself, so the jump `w_f - w_C` is taken from the previous iteration
  (`sldDispJump`).  The delay vanishes at convergence.
- **Check.** Stress error below 0.005 %; cantilever 0.946 on the old coarse mesh and 0.9933 mesh-independent (finite elements: 0.9932).

### 2.2 E2 and E3: two errors on distorted meshes

- **Symptom.** Under uniform tension on a distorted mesh, the shear stress at the boundary was wrong by about 9 % of the
  applied stress, and refinement did not reduce it.
- **Cause 1 (E2, our code).** The symmetry condition ignored that the face centre is not exactly opposite the cell centre.
  The tangential offset `G_t.d` was missing.
- **Cause 2 (E3, Loci).** `gradv3d_f` adds the normal difference to the averaged tangential gradient but does not subtract
  `G_t.d`.  On a non-orthogonal face it is wrong even for a linear field.
- **Why it was hard to find.** Correcting one alone leaves an error, so each looked innocent on its own:

  | Finest distorted mesh | Largest boundary shear stress error |
  |---|---|
  | both errors present | 9.3 % |
  | only the face gradient corrected | 9.4 % |
  | only the symmetry offset included | 0.23 % |
  | both corrected | 0.00 % |

- **Solution.** `gradient.loci` computes `grad w_f = G_t + n[(w_R - w_L) - G_t.d]/(d.n)`; Loci itself is unchanged.  All
  boundary conditions now use one closure (`include/sldBoundary.h`) that contains the offset.
- **Check.** Error below 1e-5 %.  The trial runs are in `validation/7_ablation/`.

### 2.3 E4: boundary stress only first order

- **Symptom.** In the pressurised ring, the displacement and the stress of interior cells converged with order 1.96-1.98, but the edge
  stress only with 1.0.  Kt of the plate with a hole was slow for the same reason.
- **Cause.** The tangential gradient at the boundary face was a copy of the value at the cell centre, half a cell away.
- **Solution.** Extrapolate it to the face with a slope fitted by least squares to the neighbouring cells; the normal part
  follows from the traction.  Used for the stress output only (`sldBndExtrap: 1`).
- **Tried and rejected.** Using the extrapolation inside the boundary conditions as well.  It gained almost nothing on the ring and
  raised the iterations of the finest plate mesh (W40, L3) from 46 to 64.
- **Check.** Order 1.98.  Edge stress error on ring mesh L4: 2.99 % before, 0.14 % after.
- **Price.** The slope amplifies noise on coarse triangular meshes: on the old `hole.vog` the rms error rose from 20 % to
  29 %.  Use `sldBndExtrap: 0` there.

### 2.4 E5: corner tetrahedra

- **Symptom.** The 3D manufactured solution with traction boundaries did not converge on tetrahedra within 2000 iterations.
  The residual looked harmless (3e-5), but three boundary faces had displacements 1e13 times too large.
- **Cause.** Those faces belong to one corner cell with three boundary faces and a single interior neighbour.  Its gradient
  depends on its boundary values, which depend on its gradient.  The cell can rotate about the line to its neighbour
  without resistance.
- **Solution.** Such a cell uses its neighbour's gradient in the boundary closure (`sldGradC` in `gradient.loci`).  This is still exact
  for linear fields.
- **Check.** Converges in 86 (T1) and 64 (T2) iterations; the displacement is second order on tetrahedra.

### 2.5 Smaller errors

- **E6, von Mises stress.** `tau_xz` and `tau_yz` were not computed.  Invisible in plane strain, wrong in 3D.  Added, and checked with
  uniaxial tension on an obliquely rotated mesh, where all six components are non-zero (error below 0.006 %).
- **E7, body force.** `sldBodyForce: [0,-1e5,0]` gave a syntax error, because Loci could not read this variable from `.vars`.
  Now `sldBodyForceX/Y/Z`, and formulas in `sldBodyForceField`.
- **E8, silent input errors.** A misspelled option left a direction free, and a misspelled linear solver fell back to
  `petsc`.  Unknown options, boundary names, formulas and solver names now stop the run with `INPUT ERROR` (solver names only in the package `FVM_structural_segregated`).
- **Formula parser.** Loci's own expression class could not evaluate `-x` or `x^2` and accepted unbalanced parentheses.
  `include/sldField.h` has its own small parser, tested on 16 valid formulas and a set of invalid ones.

## 3 Convergence

- **Problem.** After E1 was corrected, the cantilever needed about 14800 outer iterations (6600 before, with the wrong answer),
  the plate with a hole about 4000.  With nu = 0.49 the original solver diverged.
- **Cause.** The three components are solved separately, and their coupling is passed on only once per iteration.  Bending
  is the worst case.
- **Solution, in three parts:**
  1. **Anderson acceleration** over the last 20 iterations (`update.loci`), applied to the displacement and the lagged boundary jump together.
  2. **Correction form:** the linear systems solve for the change `dw`.  Their tolerance is then relative to the current
     residual, and `ksp_rtol=1e-2` is enough.
  3. **`sldURelax`** default raised from 0.7 to 0.99.

| Iterations to 1e-6 | Before | After |
|---|---|---|
| Cantilever | ~14800 | 23 |
| Plate with a hole | ~4030 | 24 |
| Uniaxial, nu = 0.49 | diverged | 87 |
| Uniaxial, nu = 0.499 | not tried | 530 |
| Thin plate in bending | not converged after 30000 | ~7400 |

The solution did not change: 1e-5 relative difference to the old algorithm for the cantilever.

- **Without acceleration** (`sldAndersonDepth: 0`) the ring stalls at `sldURelax: 1.0`.  The solver before the changes of
  `9a0929f` does the same, so those changes did not cause it.  With 0.9 it converges, in about 6200 iterations.
- **nu close to 0.5:** keep `sldURelax` below 1.  With 1.0 and nu = 0.499 there was no convergence in 16000 iterations.
- **Linear solvers** on the tutorial case: `petsc` 36, `fsgs` 170, `sgs` 175 iterations; `lsgs` did not converge in 1000
  and was removed from the package.
- **PETSc as default** also needed default tolerances.  Changing only the name would have used Loci's own.

## 4 Wrong diagnoses

Explanations that were stated first and turned out to be wrong.

| First explanation | What was true | How it was found |
|---|---|---|
| "The cantilever is validated" (June notes) | 0.332 of the correct deflection (E1) | the stored June output already showed it |
| Kt = 2.78 comes from copying the cell stress to the boundary | mainly the mesh: `hole.vog` has 16 faces on the hole and noisy triangles | correcting the stress gave 2.75; a Salome mesh gave 2.985 with the same solver |
| Kt must approach 3 from below on a finite plate | from above: 3.086 for W = 10a, 3.005 for W = 40a | mesh families for two plate sizes and an independent finite element solution |
| The face gradient is not the reason for the error on distorted meshes | it is one of two reasons (E3) | testing both corrections separately and together |

## 5 Cases, scripts and tools

| Problem | Cause | Solution |
|---|---|---|
| Validation scripts stopped with `KeyError: 'uDisp'` | output names now start with `sld` | names updated |
| `bar_bending.vars` did not start | the file was cut off, also in git | completed |
| `kirsch_validate.py` listed 10-50 % errors on fine meshes | interior nodes were compared with the edge formula | table corrected in the package |
| Displacement of the bar off by 0.7-3.7 % at end nodes although the stress was exact | nodal output averages cell and face values; Loci also leaves symmetry faces out of this average, but does not know the name `sldSymmetry` | errors are measured on cell and face values (`sldCell_val`, `sldFace_val`) |
| Values read back from the output were empty | `h5dump` does not write array types in binary | `common/raw.py` reads the text output |
| A trial gave exactly the old results | the edit script had stopped half-way, so the old executable ran | trial repeated from a clean build |
| The finest 3D runs ended after 0.15 s | 16 processes requested, OpenMPI allows 10 on this machine | at most 10 processes |
| `bar_uniaxial` printed only iteration 0 | not an error: `print_freq` is 50, and it converges after 18 | none needed |
| Checksum test failed in a fresh clone | the list contained runs that are not in git | separate lists for tracked files and runs |
| `.pyc` files were committed | missing ignore rule | removed, `__pycache__/` ignored |

**Measured specimen.**  The applied stress (106.26 MPa) was not in the data set and was taken from the publication.  Close to
the edges the raw data contain isolated outliers.  The material constants were not fitted: nominal steel values were used, and only the rigid motion
was removed.  The axial displacement differs by 0.96 um rms (2.1 % of its range).  The measured strain is 13 % higher on one side of the
hole than on the other, which a symmetric model cannot reproduce; the reason is not known.

## 6 Still open

- **Stress on irregular meshes** is between first and second order in 3D; on tetrahedra it is first order (2.2 % boundary error at 211000
  cells).  Next to body edges it is first order on regular meshes too.
- **Cells next to the boundary:** the stress at their centres is first order.  Use the face values.
- **Thin plates in bending** still need thousands of iterations.  A block-coupled solution is the likely remedy.
- **nu close to 0.5:** convergence was tested, the accuracy of the stress was not.
- **Kt of the specimen** was checked by mesh refinement only; the measurement does not resolve the hole edge.
- **`Combined`** still copies the cell value to traction boundaries, the pattern of E1, written there for the velocity
  (`Velocity_f = Velocity` of the cell, `traction.loci:30`).  Left unchanged on purpose; its effect there was not measured.

## 7 Lessons

1. **A small residual does not mean a correct result.**  E1 converged to 1e-9 with a wrong answer; E5 had a residual of
   3e-5 with values 1e13 times too large.
2. **Start with a problem whose exact solution is uniform or linear,** also on a distorted mesh.  It exposed E1, E2 and E3
   at once, without any question of mesh size.
3. **Refine the mesh.**  An error that does not decrease is an error in the equations; one that decreases too slowly shows
   where accuracy is lost.
4. **Two errors can hide each other.**  Test corrections separately and together.
5. **Measure where the solver computes,** at cells and faces.  Nodal averages reduced a 9 % error to 3 %.
6. **Test in 3D.**  E5 and E6 cannot appear in plane strain.

After every change to the solver: `python3 test/run_tests.py` in `FVM_structural_segregated` (17 tests, about 10 s).  It was checked with three errors put in on
purpose, among them E1 and a 1 % error in one coefficient, and found all three.
