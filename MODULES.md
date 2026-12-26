# What each module controls

One line per source file: what happens there, the main variables it computes, and the `.vars`
settings it reads.  How to use the settings: `cases/tutorial/tutorial.vars`.  The equations:
`report/main.pdf`.  Stored runs: `RUNS.md`.
Work done, errors and their solutions: `DEVELOPMENT_LOG.md` (short), `journal/journal.pdf` (with equations).

## One iteration, in order

| Step | File | What we do there |
|---|---|---|
| 1 | `traction.loci`, `symmetryBC.loci` | set the displacement on the boundary faces |
| 2 | Loci (`gradv3d`), `gradient.loci` | compute the displacement gradient in the cells, then on the interior faces |
| 3 | `traction.loci`, `symmetryBC.loci` | compute the force on the boundary faces and the new boundary displacement jump |
| 4 | `displacement.loci` | assemble the matrix and the right-hand side of the three displacement equations |
| 5 | `convergenceCheck.loci` | compute the force imbalance of every cell, the residuals, and decide whether to stop |
| 6 | `displacement.loci` | solve the three linear systems for du, dv, dw |
| 7 | `update.loci` | accelerate (Anderson) and store the new displacement |
| end | `stress.loci`, `plot.loci` | compute the stresses and write the output |

Loci orders the rules by their data dependencies, so this is the logical order, not a call list.

## Equations and algorithm

| File | What it controls | Main variables | Settings |
|---|---|---|---|
| `displacement.loci` | Equilibrium equation: implicit coefficients, explicit terms (non-orthogonal, transpose, dilatation, body force), the three linear systems, choice of the linear solver | `sldSumFluxCf` (diagonal), `sldFluxFf` (neighbours), `sldB` (right-hand side), `sldDisplacementStar` | `sldURelax`, `fluidLinearSolver` |
| `gradient.loci` | Displacement gradient on interior faces, exact for linear fields on distorted meshes; gradient used by the boundary conditions (corner tetrahedra take it from their neighbour); extrapolation of the gradient to the boundary for the stress | `sldGradF`, `sldGradC`, `sldBndGrad` | `sldBndExtrap` |
| `update.loci` | Step from iteration n to n+1 with Anderson acceleration, for cells and boundary faces together | `sldDisplacement`, `sldDispJump`, `sldAAGam` (weights) | `sldAndersonDepth` |
| `stress.loci` | Strain, Cauchy stress and von Mises stress in the cells and on the boundary faces | `sldSigma_xx` ... `sldSigma_yz`, `sldSigma_vm`, `sldSigmaF` (boundary) | - |
| `geom.loci` | Mesh geometry: centroid distances, S = E + T split | `distanceVec`, `Ef`, `Tf` | - |

<!-- equations -->
## Where each equation is

Equation numbers of `report/main.pdf`; written by `report/scripts/module_equations.py`.

| Equation | Content | File | Name in the code |
|---|---|---|---|
| (2.13) | Lame constants from E and nu | `varFileInputs.loci` | `sldLambda` |
| (2.16) | thermal stress beta (T - T0) | `varFileInputs.loci` | `sldThermF` |
| (2.23) | force balance of a cell | `displacement.loci` | `sldB` |
| (2.26) | gradient at the cell centre (least squares) | Loci, `gradv3d` | - |
| (2.33) | gradient on an interior face | `gradient.loci` | `sldGradF` |
| (2.36) | implicit and explicit part, S = E + T | `geom.loci` | `Ef` |
| (2.38) | implicit coefficient of a face | `displacement.loci` | `sldFluxFf` |
| (2.42), (2.43) | matrix and right-hand side | `displacement.loci` | `sldSumFluxCf` |
| (2.46), (2.47) | traction and displacement jump on a boundary face | `include/sldBoundary.h` | `setTangential` |
| (2.48) | normal derivative from a traction | `include/sldBoundary.h` | `fromTraction` |
| (2.49), (2.50) | normal derivative, fixed and mixed components | `include/sldBoundary.h` | `prescribed` |
| (2.60) | traction boundary with temperature | `traction.loci` | `sldThermF` |
| (2.54), (2.56) | symmetry plane | `symmetryBC.loci` | `symmetry` |
| (2.63) | gradient extrapolated to the boundary face | `gradient.loci` | `sldBndGrad` |
| (2.64) | correction form: linear systems | `displacement.loci` | `sldUInt_B` |
| (2.64) | correction form: force imbalance R | `convergenceCheck.loci` | `sldMomImbalance` |
| (2.68), (2.69) | Anderson acceleration | `update.loci` | `sldAAGam` |
| (2.10), (2.16) | stress in the cells and on the boundary faces | `stress.loci` | `sldSigmaF` |
| (2.70) | von Mises stress | `stress.loci` | `sldSigma_vm` |
<!-- /equations -->

## Boundary conditions

| File | Boundary | Options |
|---|---|---|
| `include/sldBoundary.h` | The relation between traction, displacement and normal derivative on one face; all boundary conditions use it | - |
| `include/sldField.h` | Reads a value that is a number or a formula of x, y, z, and evaluates it | - |
| `traction.loci` | `sldTraction`, `sldPressure`, `sldMixed`; also the boundary displacement, face force and matrix entry of these and of `sldFixedDisp` | `sldTWall`, `sldPWall`, `sldFixU`, `sldFixV`, `sldFixW` |
| `fixedDisp.loci` | `sldFixedDisp`: reads the prescribed displacement | `sldDispWall` |
| `symmetryBC.loci` | `sldSymmetry`: symmetry plane | - |

## Input, start and stop, output

| File | What it controls | Settings |
|---|---|---|
| `main.loci` | Program start: reads the case and mesh, checks the boundary options and formulas and stops on an error, groups the boundary faces, sets the PETSc default, starts the solution | `PETSCSolverControls` |
| `varFileInputs.loci` | Declares the settings with their defaults; Lame constants from E and nu; body force, constant and as a formula; thermal stress (3 lambda + 2 mu) alpha (T - T0) from a given temperature | `sldE`, `sldNu`, `sldBodyForceX`, `sldBodyForceY`, `sldBodyForceZ`, `sldBodyForceField`, `sldAlpha`, `sldTRef`, `sldTemperatureField` |
| `initialValues.loci` | Displacement at iteration 0 | `sldU_init`, `sldV_init`, `sldW_init` |
| `convergenceCheck.loci` | Force imbalance (right-hand side of the linear systems), residual table, decision to stop | `epsilon`, `stop_iter`, `print_freq` |
| `plot.loci` | Field output for ParaView (`extract -vtk`); cell and boundary-face values without averaging (`output/sldCell_val.*`, `sldFace_val.*`) | `plot_freq`, `plot_modulo` |

## Linear solvers

| File | What it controls | Settings |
|---|---|---|
| `linearSolverFSGS.loci` | Gauss-Seidel (`fsgs`), from flowPsi | `gauss_seidel_iter` |
| `linearSolverSGS.loci` | Symmetric Gauss-Seidel (`sgs`), from flowPsi | `gauss_seidel_iter` |
| `linearSolverLSGS.loci` | `lsgs`, from flowPsi; does not converge in the tutorial case, do not use | - |

PETSc (`petsc`, default) is called through Loci and has no file here; its settings are in
`PETSCSolverControls` (default set in `main.loci`).  Tutorial case: 36 iterations with `petsc`, 170 with `fsgs`, 175 with `sgs`.

## Headers

`solid.lh` declares the solver variables, `include/flowPsi.lh` and `include/flowTypes.h` those of the
flowPsi linear solvers.  `include/bcTools.h` and `include/readGrid.h` are used by `plot.loci`,
`include/periodic.h` by `linearSolverLSGS.loci`.

Not used by any source file: `flowPsiIO.h`, `gridComponent.h`, `initialConditions.h`,
`interpolate_file.h`, `inviscidFlux.h`, `root.h` (all in `include/`).
