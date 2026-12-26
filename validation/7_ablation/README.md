# Effect of single terms

| File | Runs | Content |
|---|---|---|
| `distorted_mesh.txt` | `runs/distorted_<build>_<bc>_<mesh>` | `base`: commit 00cffe5, `gf`: with the new face gradient; `sym`: symmetry planes, `mix`: mixed condition instead, which contains the term G_t.d |
| `ring_edge.txt` | `runs/ring_extrap<0,1>_<mesh>` | edge stress with the cell gradient copied (0) or extrapolated (1) |
| `hole_edge.txt` | `runs/hole_extrap<0,1>_<mesh>` | the same for the plate with a hole; `triangles`: `benchmarks/hole.vog` |

`trial_builds/base.diff` and `gf.diff` turn commit 00cffe5 into the two trial solvers.
The `ring L*` lines at the end of `distorted_mesh.txt` belong to `runs/ring_base_<mesh>`.
