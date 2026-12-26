# FVM_structural_segregated

Finite volume solver for static, small-strain, isotropic linear elasticity in three dimensions, on
unstructured meshes and in parallel, built on the [Loci](https://github.com/EdwardALuke/loci) framework.
The three displacement components are solved one after the other (segregated) and the outer iteration is
accelerated with Anderson's method.

This is the finished segregated solver, kept separate from `FVM_structural`, where development continues.

## Quick start

```
export LOCI_BASE=/path/to/loci          # directory with Loci.conf; default ~/local/loci.  Loci needs PETSc.
make -j8                                # -> ./solid, about one minute
python3 test/run_tests.py               # about ten seconds; 17 tests must pass

mkdir -p cases/tutorial/runs/first && cd cases/tutorial/runs/first
cp ../../tutorial.vars . && ln -s ../../tutorial.vog .
../../../../solid tutorial              # or: mpirun -np 4 ../../../../solid tutorial
extract -vtk tutorial 0 sldUDisp sldVDisp sldSigma_xx sldSigma_vm     # -> tutorial_vtk.0/Volume.vtu for ParaView
```

`extract` belongs to Loci and takes at most five fields per call.  Meshes are Loci `.vog` files;
`ugrid2vog -m case` converts `case.ugrid`, `vogcheck case` checks the result.

## What it can do

| | |
|---|---|
| Loads | traction, pressure, body force, thermal stress for a given temperature |
| Supports | prescribed displacement, single components (`sldMixed`), symmetry plane |
| Position dependence | every value above may be a formula of x, y, z in quotes, e.g. `sldPWall="9810*(2-y)"` |
| Output | displacement, stress components, von Mises stress; cell and boundary-face values without averaging |

It cannot do: dynamics, large deformation, plasticity, several or anisotropic materials, contact, heat conduction.

## Good to know

- **Mesh.** The displacement is second-order accurate on every mesh.  The stress is second order inside regular
  meshes and first order on distorted or tetrahedral ones: use hexahedra where the stress matters.
- **Boundary stress.** Use the face values (`output/sldFace_val.*`, or the nodal output on the surface), not the
  values at the centres of the boundary cells.  On coarse triangular meshes set `sldBndExtrap: 0`.
- **Thin plates and shells in bending** and **nu close to 0.5** converge slowly.  For nu near 0.5 keep `sldURelax` below 1.
- **2D cases** are one cell thick with `sldSymmetry` on front and back (plane strain).
- **Memory.** The Anderson history takes about 2 KB per cell.

## Folders

| | |
|---|---|
| `*.loci`, `solid.lh`, `include/` | the solver; `MODULES.md` says what each file does and which equation of the report it contains |
| `cases/tutorial/` | `minimal.vars` (shortest case), `tutorial.vars` (every setting, with its default) |
| `report/main.pdf` | derivation step by step, verification with contour plots and error maps, comparison with an experiment, limitations |
| `test/` | the test above; run it after every change to the solver |
| `validation/` | cases of the report: mesh scripts (Salome), meshes, results; how to repeat them |
| `benchmarks/` | older cases on Pointwise meshes |
| `DEVELOPMENT_LOG.md` | what was done, which errors came up, and how they were solved |
| `journal/journal.pdf` | the same work as a journal: each problem with its equations, reasoning and tests |
| `RUNS.md` | list of all stored runs (the runs themselves are not in git) |

## Third-party parts

`linearSolverFSGS.loci`, `linearSolverSGS.loci` and some headers in `include/` come from flowPsi (Mississippi State University) and
are under the GNU General Public License, version 3 or later; see the file headers.  The measurement in
`validation/11_experiment/data/` is by Tröger et al., CC BY 4.0, doi:10.5281/zenodo.11257192.
