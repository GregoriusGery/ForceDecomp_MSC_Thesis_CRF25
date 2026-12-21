# MATLAB post-processing

Set the folder variable at the top of a script to a run's `edited/` folder (paths are relative to the repository root).

The first three scripts below were written for the unstructured-mesh results only.

| Script | Use |
|---|---|
| `compareDecomp_STAR_3D_tab_v1.m` | Energy, exergy and enthalpy decomposition of the 3D cylinder (`runs/unstructured/cyl3D_Re5000/edited`). Rebuilds nested CVs from contiguous slabs. |
| `GCI_cylinder.m` | Grid Convergence Index (Celik et al. 2008) for mean Cd and Strouhal number. Expects `results/<coarse|medium|fine>/edited/` mesh-study data, which is not in this repository. |
| `compare_cd_v2.m` | Cd and lift comparison plots from `Cd_Monitor.csv` and `lift_Monitor.csv`. |
| `compareDecomp_STAR_2D.m`, `compareDecomp_STAR_2D_tab.m`, `compare_STARxFLUENT_2D.m`, `strouhal_calc_2D.m` | Written for the baseline runs in `runs/duplessis_structured/`. They use the older monitor names, so they do not read the new unstructured data directly. |
