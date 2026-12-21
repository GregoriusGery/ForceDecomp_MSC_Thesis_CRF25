# Runs

Layout: `runs/<mesh>/<case>[/<level>]/`

- `<mesh>` is `duplessis_structured` or `unstructured`.
- `<case>` is `cyl2D_Re140`, `cyl2D_Re5000`, `cyl3D_Re140`, `cyl3D_Re5000` or `windsor`.
- For the unstructured mesh, a mesh-sensitivity study adds `coarse/`, `medium/`, `fine/` below the case.

Every run folder contains exactly these items:

| Item | Content |
|---|---|
| `setup/` | STAR-CCM+ Java macro(s) and `config_history.txt` |
| `sim/` | final `.sim` file (Git LFS) |
| `edited/` | exported monitor CSVs after `tools/star_editor.py` |
| `tools/` | `star_editor.py` |
| `metadata.yml` | mesh, time step, solver and result summary (copy `_template/metadata.yml`) |
| `results.md` | result table and plots for this case |

Do not add other top-level items. If a run lacks one of these, say why in `metadata.yml` (`notes:`).
