# app/shared

Code loaded by more than one simulation page. Every file here has **one** copy. If you fix something here, the fix applies to every phase that loads the file.

| Folder | Contents | Used by |
|--------|----------|---------|
| `./` | `performance.js` (FPS/timing overlay), `sampling-utils.js` | most pages |
| `iga/` | 2D NURBS engine, presets, h/p/k refinement, linear + nonlinear IGA solvers | Phases 2–5 |
| `rom/` | POD/Galerkin ROM engine | Phase 3+ |
| `phase-1/` | 1D basis/NURBS modules (ES modules), basis plot, page styles | 1.x, `iga-sim`, `iga-sim-nl` |
| `phase-2/` | ROM snapshot exporter | 2d1, 2d2 |
| `phase-3/deim/`, `udeim/`, `ecsw/` | Hyper-reduction setup, training, online and audit modules | 3.4x, 3.5x, 4.1x |
| `phase-4/` | Implicit dynamics core | 4.0, 4.2 |
| `phase-5/pod-rom/` | POD pipeline (snapshots, trainer, ECSW, charts, audit) | 5.1a, 5.1b, 5.2 |
| `phase-5/plate-hole/` | Plate-with-hole geometry and UI | 5.3, 5.3a, 5.3b |

## Loading

- **New pages:** use the ES module entry points.
  ```js
  import { NURBS2D, NURBSPresets, IGA2DSolver, IGANonlinearSolver } from '../../shared/iga/index.js';
  import { ROMEngine } from '../../shared/rom/index.js'; // needs ml-matrix loaded on the page
  ```
- **Older pages:** keep their classic `<script src>` tags. The engine files support both styles, so no change is needed.

## Rules
- To change behaviour in only one phase, copy the file into that phase's own `src/`, point that page at the copy, and edit the copy.
- Most files are classic scripts that define globals, so script order in each page's `index.html` matters. The `phase-1/*.js` files are ES modules.
