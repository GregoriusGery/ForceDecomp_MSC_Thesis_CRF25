# Unstructured mesh family

Parametric unstructured meshes built in STAR-CCM+, with fewer cells than the structured baseline so that the 3D Re 5000 IDDES case can finish. Settings are in `mesh_settings.yml`.

## 2D settings

| Parameter | Coarse | Medium | Fine |
|---|---|---|---|
| BOI 1 / 2 / 3 size (% of L_ref) | 8 / 20 / 50 | 4 / 10 / 25 | 2 / 5 / 12.5 |
| Surface curvature (points per circle) | 36 | 72 | 144 |
| Cells | n/a | 552,045 | 2,188,169 |

Common: surface growth rate 1.1, maximum size 1000 %, domain matching the baseline (50D upstream/above/below, 200D downstream). Prism layers: first-cell height from the Re 5000 case, stretch 1.1, last layer matched to the innermost BOI size, total thickness capped at 0.5D.

## Mesh sensitivity (2D Re 140, constant Courant number across levels)

| Quantity | Fine value | Order p | GCI (fine) |
|---|---|---|---|
| Cd | 1.32033 | 2.68 | 0.025 % |
| Shedding frequency | 3.97175 Hz | 1.81 | 0.29 % |

## Files

- `mesh_2D_VSC_7_med.ccm`: 2D medium mesh.
- `mesh_3D_v1_med.ccm`: 3D medium mesh (about 1.9 GB). Too large for GitHub, so it is not stored in this repository.

The large meshes are archived on Zenodo: [10.5281/zenodo.25500346](https://doi.org/10.5281/zenodo.25500346). Download them into this folder to run the cases.
