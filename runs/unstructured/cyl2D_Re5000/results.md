# cyl2D_Re5000: results summary

Medium mesh (223,936 cells), dt = 6.06e-5 s, 1.0 s of flow time, 64 cores.

| Quantity | Medium mesh | Extrapolated (3 grids) | GCI fine | Reference |
|---|---|---|---|---|
| Cd | 1.64317 | 1.6824 | 0.69 % | experiment about 1.0; du Plessis et al. (2025, 3D IDDES) 0.9971 |
| Shedding frequency | 188.4938 Hz | not extrapolated (oscillatory) | 1.97 % (conservative) | |
| Strouhal number | 0.2403 | 0.236 +/- 0.005 | | experiment about 0.21 |

This 2D case over-predicts Cd and St versus experiment (a known 2D artefact). It is a converged 2D test bed for the decomposition, not a validation case.

Source: mesh-study log, `mesh/unstructured/README.md` (Part D2). Data: `edited/`.

Force-decomposition plots: TODO.
