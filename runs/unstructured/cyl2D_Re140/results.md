# cyl2D_Re140: results summary

Medium mesh (223,936 cells), dt = 2.5e-3 s, 8 s of flow time, 64 cores.

The flow is laminar, but the SST k-omega turbulence model is kept on, as in all cases (pseudo-laminar setup).

| Quantity | Medium mesh | Extrapolated (3 grids) | GCI fine | Reference |
|---|---|---|---|---|
| Cd | 1.30988 | 1.3135 | 0.104 % | Qu et al. (2013): 1.303 |
| Shedding frequency | 3.9415 Hz | 3.9728 Hz | 0.30 % | |
| Strouhal number | 0.1795 | 0.1809 | | Qu et al.: 0.181 |

Source: mesh-study log, `mesh/unstructured/README.md` (Part D1). Data: `edited/`.

Force-decomposition plots: TODO.
