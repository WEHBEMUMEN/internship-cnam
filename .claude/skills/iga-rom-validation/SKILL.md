---
name: iga-rom-validation
description: Theory and validation workflow for the CNAM internship's geometrically nonlinear IGA solvers and reduced-order models (POD, Galerkin, DEIM/ECSW hyper-reduction). Use this whenever someone in this repo questions whether a simulation's results are correct or physical ("the outcome isn't real", "the ROM doesn't match", "is the nonlinear solver right?", "why does the beam stretch?"), wants a solver checked against beam theory or the elastica, wants a ROM tested against the full-order model, or asks how the Total Lagrangian formulation, Green–Lagrange strain, B_NL, geometric stiffness, the reference-mapping pullback, POD or ECSW/NNLS work in the code. Also use it before changing any solver or ROM training code, so the change is validated the same way. For 3D (Phase 6) ECSW, pair it with the ecsw-3d-implementation skill.
---

# IGA + ROM validation and theory

The simulations in `app/simulations/` are research and teaching tools. A result can be numerically "converged" and still be physically meaningless, or a ROM can look smooth while being 30–90% off. This skill gives a repeatable way to tell which, with evidence, before anything is changed.

The core idea: **run the page's own solver headless in Node and compare it with something trustworthy**, such as analytic theory, the full-order model, or a finer mesh. Change code only once a comparison has pinned down the cause.

## When the question is theory

Read `references/theory.md`. It derives what the code implements: Total Lagrangian kinematics, Green–Lagrange strain, B_NL, K_mat + K_geo, Newton with load stepping, the 5.3-family pullback mapping, Newmark + Rayleigh dynamics, POD by snapshots, Galerkin, and ECSW with Lawson–Hanson NNLS. Section 10 maps each piece to a file. When explaining, connect the equations to those lines of code; when checking code, compare term by term (e.g. each B_NL row, the K_geo stress contraction, det J_φ in the integration weight).

## When the question is "is this result right?"

Work through these steps in order. Each answers one question, and skipping ahead tends to blame the wrong layer.

1. **Pin down the page and the symptom.** Several pages are "nonlinear" and they use different solvers (table in `references/repo-map-and-pitfalls.md`). Ask which page and what looks wrong if it isn't clear; it changes everything downstream.

2. **Reproduce headless with the page's exact setup.**
   - `node scripts/load-page-scripts.js <repoRoot> app/simulations/<page>/index.html` lists the page's scripts and marks which to load (physics) versus skip (UI, page wiring).
   - Read the page's main.js / ui-manager for geometry, mesh, BCs, loads, material and solver options, and reproduce them exactly.
   - Load the physics files with `loadScripts()` from that script and call the solver directly.

3. **Check the numerics against theory** (static or nonlinear solvers):
   - `node scripts/cantilever-benchmark.js <repoRoot> [--mesh page3a|fine] [--loads …]` runs the shared `IGANonlinearSolver` and prints linear IGA vs Timoshenko, nonlinear IGA vs the exact elastica, the NL/linear ratio (shear cancels, so this is the sharpest test), Newton convergence, stretch and root strain.
   - Separate *formulation* errors (fine mesh disagrees with theory) from *discretisation* errors (only the coarse page mesh disagrees) by running both meshes.
   - `scripts/beam-theory.js` has `timoshenkoTip`, `elastica` and `firstBendingFrequency` for your own scenarios. Run it with no arguments to self-check it against Bisshopp & Drucker.

4. **Check physical realism.** Report the strain level next to every displacement. Above ~5% strain, the SVK model itself stops being meaningful (see theory §2); above ~0.12%, real steel would yield. Many "unreal" results come from load ranges and thick geometries, not from bugs. Say so plainly, with numbers.

5. **Check the ROM against the FOM** (pages with POD/ECSW/DEIM):
   - Compare Galerkin vs FOM first. That error is the basis quality. Then compare ECSW vs Galerkin, which isolates the hyper-reduction error. This tells you which layer is broken.
   - Test **out of sample**: amplitudes, frequencies and shapes that were not in the training snapshots. In-sample tests flatter the ROM.
   - `node scripts/rom-vs-fom-53b.js <repoRoot> [--quick]` does this for 5.3b and is the template for other pages (swap the file list, solver API and probe DOF). `scripts/rom-math.js` provides `pod`, `nnls`, `ecswWeights` and `errors` for testing a candidate training *before* editing the page.
   - Inspect the training code: what the snapshots are (load level vs operating range, synthetic vectors), whether the NNLS weights are actually used, and whether element indices are hard-coded for one mesh.

6. **Form one hypothesis and test it in a scratch script** (e.g. "a POD basis from FOM snapshots fixes Galerkin"). Only then change the page, and keep the change to the root cause.

7. **Verify the change with the page's own code.** Rerun the same comparisons on the edited page with nothing injected, include a regression check of unchanged behaviour, and bump the page's `?v=` cache-buster. Browser rendering is not covered by these scripts; tell the user what still needs a look in the browser.

## Reporting

Lead with the answer (correct / discretisation error / outside model validity / ROM basis / ROM weights / UI bug), then the evidence table: quantity, reference value, computed value, error. Include the strain level and whether the comparison was out of sample. Keep scratch scripts in the session scratchpad. The bundled scripts here are the reusable ones; extend them rather than rewriting.

## Pitfalls

`references/repo-map-and-pitfalls.md` lists the traps that already cost time in this repo. Check it before trusting a surprising number. The usual suspects: loads ignored without `type: 'nodal'`, no convergence flag from `solveNonlinear`, diagnostics that assume a basis size, shape setters that retrain, and comparing a shear-deformable continuum directly with the elastica.
