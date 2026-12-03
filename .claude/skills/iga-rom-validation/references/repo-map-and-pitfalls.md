# Repo map and known pitfalls

## Which page uses which nonlinear solver

| Pages | Solver | Load / API notes |
|---|---|---|
| 3A, 3.2, 3.3, 3.4b, 3.4c, 3.5b, 3.5c, 4.0, 4.1a, 4.1b, 4.2 | `IGANonlinearSolver` (app/shared/iga/iga-nonlinear.js) | `solveNonlinear(patch, bcs, loads, {iterations, tolerance, steps, isLinear})`; loads `{type:'nodal', i, j, fx, fy}`; returns `{u, residualHistory:[{step, iter, norm}], diverged?}` |
| 2c, 2c1 | `IGA2DSolver.solveNonlinear` (app/shared/iga/iga-solver-2d.js; 2c1 uses its own copy src/fom-solver.js) | loads `{i, j, fx, fy}` (no type); returns `{u, residualHistory:[numbers]}` |
| 5.3b | `MappingSolver` (iga-sim-5.3b/src/core/solver.js), own TL assembly | dynamic; `stepDynamics(mu, r, runNaive, runMapped)` |
| 5.1a, 5.1b, 5.2 | shared/phase-5/pod-rom/* + local solver-bridge/solver-extensions | POD pipeline; read the page before reusing 5.3b assumptions |
| 6, 6a (3D) | iga-sim-6*/src/core/solver-3d.js | linear only, no Newton; see the ecsw-3d-implementation skill |

Find the page's script order with `node scripts/load-page-scripts.js <root> <page>/index.html`.

## Loading a page in Node

- Classic scripts: `vm.runInThisContext` in order, with `globalThis.window = globalThis` (scripts/load-page-scripts.js). Top-level classes become shared globals as in the browser.
- Skip UI files (ui-manager, visuals, dom-manager, charts, main.js wiring). They touch `document` and throw.
- ES-module pages (1.x: `<script type="module">`): copy the needed files into a scratch folder with `{"type":"module"}` in package.json and `import()` them; don't vm-load them.
- New shared ES entry points: `app/shared/iga/index.js`, `app/shared/rom/index.js` (needs `window.mlMatrix` for ROMEngine).
- Page setup (geometry, BCs, loads, material) lives in the page's main.js / ui-manager. Read it and reproduce it exactly; don't guess.

## Pitfalls seen in this repo (each cost time once)

1. **Loads silently ignored.** `IGANonlinearSolver` only applies loads with `type: 'nodal'`. Without it you get u = 0 and residual NaN, which looks like a solver bug.
2. **No convergence flag.** `solveNonlinear` returns the last iterate even if Newton did not converge, and flags only NaN. Check `residualHistory` per step.
3. **Debug logging floods output.** Set `solver._debugMath = false` (IGANonlinearSolver) and silence `console.log` while running; restore it before printing results.
4. **Page diagnostics assume a fixed basis size.** 5.3b's step-10 diagnostic reads `Phi[1]`. It crashes for a 1-mode basis. In experiments set `solver.stepCount = 1000` or run with `runNaive=false` (diagnostics only run when both domains run).
5. **Shape setters retrain.** In 5.3b, `solver.mu = …` / `solver.r = …` retrain the ROM (~0.2–0.45 s each). Set `_mu` / `_r` directly only if you deliberately want to skip retraining.
6. **Comparing at the wrong load scale.** Large slider loads drive thick-beam strains to 20–60%. The solver is then "correct" for SVK but physically meaningless. Always report strain alongside displacement.
7. **Elastica vs continuum offset.** The elastica has no shear or stretching, so continuum IGA deflects ~3% more for L/H = 5 even at small loads. Compare NL/linear *ratios*, or use L/H ≥ 20, before calling a gap a bug.
8. **In-sample ROM tests flatter the ROM.** A POD basis built from the test trajectory reached 0.1% error; the honest out-of-sample number was 0.5–1.2%. Always test on unseen settings.
9. **Line endings.** Page files are CRLF in the working tree (core.autocrlf=true). When patching with scripts, keep each line's ending; check with `git diff -w`.
10. **Cache busting.** Pages load scripts with `?v=…`. Bump it after changing a solver, or the browser keeps the old copy.

## Session results worth remembering (2026-12-02)

- Shared `IGANonlinearSolver`: linear matches Timoshenko within 0.15% on a 40×4 cubic mesh; the NL/linear ratio matches the elastica within 0.3% at α = 0.68. Formulation is correct.
- 3A's 4×2 quadratic mesh is ~8% too stiff. Its default load (500) already gives ~7–8% root strain.
- 5.3b before the ROM fix: ECSW vs FOM errors 21–91% (uniform weights, 1.5-load static snapshots, synthetic tension mode). After (16 static snapshots up to the slider maximum, 4 POD modes, NNLS ECSW): 0.2–1.2%, 7–10/19 elements, out of sample.
