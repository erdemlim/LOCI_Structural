# Development history

Runs made while the solver was being changed, most of them with older solver versions.  They document how a decision was made;
use the numbers of `1_uniaxial` to `6_checks` for results.

| Folder | What was tried |
|---|---|
| `1_traction_fix` | Traction boundary before (`*_build`, `uni`) and after the correction of the boundary displacement; body force; rotated mesh |
| `2_acceleration` | Anderson depth, inner tolerance, relaxation, nu near 0.5, thin plate bending (`*plate*`) |
| `3_boundary_conditions` | First tests of `sldPressure` and `sldMixed`, also on a rotated mesh with 1 and 4 processes |
| `4_first_salome_meshes` | First ring and plate-with-hole mesh families |
| `5_face_gradient` | New interior face gradient alone |
| `6_stress_extrapolation` | Boundary stress: name ends in 0 = cell gradient copied, 1 = extrapolated, 2 = extrapolated also inside the boundary conditions |
| `7_relaxation` | Ring L2, `<old or new solver>_<sldURelax>_<sldAndersonDepth>` |
| `8_petsc_default` | Clamped beam: default against explicit PETSc settings, `fsgs` |
