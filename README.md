# Far-Field Thermodynamic Drag Decomposition of Canonical Bluff Bodies and Automotive Flows

Simulation set-ups, meshes and post-processing for the MSc thesis of Gery Gavindra (Cranfield University, 2026), part of the Force Decomposition Project in collaboration with Ford Motor Company.

The thesis applies a far-field exergy/enthalpy drag decomposition with nested control volumes to the 2D and 3D circular cylinder at Re 140 and Re 5000, then to the Windsor squareback body. STAR-CCM+ runs are set up with Java macros; post-processing is in MATLAB and Python.

## Repository layout

```
mesh/
  duplessis_structured/   structured grids from J. du Plessis (baseline)
  unstructured/           unstructured mesh family and its settings
runs/
  duplessis_structured/   cases run on the baseline grids
  unstructured/           cases run on the unstructured meshes
  _template/              metadata.yml template for a new run
postprocessing/
  matlab/                 decomposition plots, Strouhal number, STAR vs Fluent
docs/                     method notes and figures
```

Every run folder has the same contents (see [runs/README.md](runs/README.md)): `setup/`, `sim/`, `edited/`, `tools/`, `metadata.yml`, `results.md`.

## Status

| Case | Baseline grid (du Plessis) | Unstructured mesh (medium) |
|---|---|---|
| 2D cylinder, Re 140 | done (v6) | done |
| 2D cylinder, Re 5000 | done (v9) | done |
| 3D cylinder, Re 140 | URANS stage | not run |
| 3D cylinder, Re 5000 | not run | done (URANS then IDDES) |
| Windsor body | not run | in preparation |

## How to use

1. Open a run folder, for example `runs/duplessis_structured/cyl2D_Re140/`.
2. `setup/` holds the STAR-CCM+ Java macro and `config_history.txt`, the log of settings tried on the 2D cases. The formulations are in the Java macro. All parameters are stored in the automation tab, so you can change them after running the macro.
3. `edited/` holds the exported monitor data after `tools/star_editor.py`. The script only reorders columns and rounds the physical time in the first column, because STAR-CCM+ sometimes writes 5.0 s as 4.99999999.
4. `sim/` holds the `.sim` file of the final run for the baseline runs (large files, see Git LFS below). The unstructured runs do not include `.sim` files.
5. From `postprocessing/matlab/`, set `folder_name` at the top of the script to a run's `edited/` folder.

## Large files

`.sim` files are tracked with Git LFS (`git lfs install` before cloning). The large meshes, including the 3D mesh, are archived on Zenodo: [10.5281/zenodo.25500346](https://doi.org/10.5281/zenodo.25500346). See `mesh/unstructured/README.md`.

## Credits

The baseline grids, domain definitions and 2D time-step approach come from the work of Justin du Plessis. Please cite his thesis and papers alongside this repository (see `CITATION.cff`).

## License

MIT, see `LICENSE`. Third-party meshes keep their original terms.

## Contact

ggerygavindra@gmail.com
