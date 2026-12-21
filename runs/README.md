# Runs

Layout: `runs/<mesh>/<case>/`

- `<mesh>` is `duplessis_structured` or `unstructured`.
- `<case>` is `cyl2D_Re140`, `cyl2D_Re5000`, `cyl3D_Re140`, `cyl3D_Re5000` or `windsor`.
- All unstructured runs use the medium level of the V7 family. The mesh study itself is documented in `mesh/unstructured/README.md`, not as run folders.

Every run folder contains these items:

| Item | Content |
|---|---|
| `setup/` | STAR-CCM+ Java macro(s) and, for the baseline runs, `config_history.txt` |
| `edited/` | exported monitor CSVs after the tidy-up script in `tools/` |
| `tools/` | the tidy-up script (`star_editor.py`) |
| `metadata.yml` | mesh, time step, solver and result summary (copy `_template/metadata.yml`) |
| `results.md` | result summary for this case (unstructured runs) |
| `sim/` | final `.sim` file (Git LFS). Present only for the baseline runs. |

If a run lacks one of these, say why in `metadata.yml` (`notes:`).
