# Phase error tests

Each test runs a page's own physics code headless in Node and compares one number with a trusted reference: an
analytic solution (beam theory, the elastica, Kirsch, annulus torsion, Turek–Hron CSM), a finer mesh, or the
page's own full-order model when the test is about a reduced model. It reports the error against a limit.

```
cd tests && npm install                # ml-matrix 6.11.1 and mathjs 11.8.0, the versions the pages load from the CDN
node tests/run-all.js                  # every phase (about 15 minutes)
node tests/run-all.js 3 4              # only the phase-3* and phase-4* files
TEST_ONLY=csm1 node tests/run-all.js   # only tests whose id contains "csm1"
node tests/run-all.js --md report.md   # also write the table as markdown
```

The exit code is 1 when a test fails or crashes.

## How the pages are run

- `lib/harness.js` loads classic `<script>` files in order with `vm.runInThisContext`, as the browser does, so
  top-level classes become globals. Each `phase-*.test.js` runs in its own process because several pages declare
  classes with the same name. 4.1 and 6 also start child processes for the same reason.
- `lib/page-app.js` loads every local script a page's `index.html` lists, including its UI files. Three.js, Chart.js and the DOM are
  stubbed, input defaults are read from the page's HTML, and the page's own app class is constructed. Training and
  solve methods run as they do in the page; only rendering is skipped. `Math.random` is seeded.
- Phase 1 pages are ES modules and are imported directly.

## Files

| File | Pages | References |
|---|---|---|
| `phase-1` | 1.4–1.8 | partition of unity, derivatives vs finite differences, beams vs Roark, nonlinear beam vs finite differences |
| `phase-2`, `phase-2d` | 2.x, 2C, 2D | sphere and circle geometry, rigid-body modes, Timoshenko, Kirsch, elastica, affine stiffness split |
| `phase-3` | 3A, 3.2, 3.3 and the shared `IGANonlinearSolver` | Timoshenko, elastica, consistent tangent, element vs global force, annulus torsion |
| `phase-3.4a` … `phase-3.5c` | DEIM, UDEIM and ECSW pages | page training, then ROM vs the page's full model at unseen loads (`lib/hyper-rom.js`) |
| `phase-4` | 4.0, 4.2 | total mass, eigenperiod, dynamic amplification, static steady state, Turek–Hron CSM1 and CSM3 |
| `phase-4.1` | 4.1a → 4.1b | exported package, ECSW reduced force, online ROM vs full static and transient |
| `phase-5.1a`, `5.1b`, `5.2` | shape-parametric POD | Kirsch, page training sweep, then POD and ECSW vs the full model on an unseen shape (`lib/pod-geometry.js`) |
| `phase-5.3`, `5.3a`, `5.3b` | mapping solver | mapped vs naive full model, then Galerkin and ECSW vs the mapped full model (`lib/mapping.js`) |
| `phase-6` | 6, 6a | full model vs Timoshenko and response to E; Galerkin and ECSW vs the full model (6: load cases, 6a: unseen notch); the notch must soften the beam |

A failing test is a finding, not a broken test. The detail column says what the page does and, where known, why.
