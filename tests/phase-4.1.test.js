// Phase 4.1a (offline ROM trainer) → 4.1b (online hyper-reduced simulator): the page pipeline end to end.
// 4.1a and 4.1b declare classes with the same names, so 4.1a trains in a child process (this file with STAGE=train)
// and hands its exported package over as JSON, like the "Export" / "Import" buttons do.
const { spawnSync } = require('child_process');
const { test, report, relL2, quietlyAsync } = require('./lib/harness');
const { loadPage } = require('./lib/page-app');

const raf = () => { globalThis.requestAnimationFrame = (cb) => { setImmediate(() => cb(0)); return 0; }; };

// ── Stage 1 (child process): train with the 4.1a page ─────────────────────────────────────────────────────
async function trainStage(refine) {
    loadPage('4.1a'); raf();
    const app = globalThis.app;   // app-core.js creates window.app = new OfflineLab()
    if (refine) { app.updateRefinement(refine.h, refine.p); document.getElementById('input-h').value = String(refine.h); document.getElementById('input-p').value = String(refine.p); }
    await app.runTraining();
    const pkg = app.trainer.package, s = app.fom, patch = app.patch, nV = patch.controlPoints[0].length;
    // Reduced internal force at an unseen static state (650 N): ECSW sum vs exact projection, with the page's own fom and weights
    const F = new Float64Array(app.dyn.dofs), nU = patch.controlPoints.length;
    for (let j = 0; j < nV; j++) F[((nU - 1) * nV + j) * 2 + 1] = -650 * (patch.V[j + patch.q + 1] - patch.V[j]) / (patch.q + 1);
    const loads = []; for (let k = 0; k < F.length; k += 2) if (F[k] || F[k + 1]) { const n = k / 2; loads.push({ type: 'nodal', i: Math.floor(n / nV), j: n % nV, fx: F[k], fy: F[k + 1] }); }
    const bcs = Array.from({ length: nV }, (_, j) => ({ i: 0, j, axis: 'both', value: 0 }));
    const u = s.solveNonlinear(patch, bcs, loads, { iterations: 30, steps: 10, tolerance: 1e-10 }).u;
    const Phi = pkg.phi, k = pkg.k, fint = s.calculateInternalForce(patch, u);
    const exact = Array.from({ length: k }, (_, c) => Phi.reduce((a, row, i) => a + row[c] * fint[i], 0));
    const nElemV = [...new Set(patch.V)].length - 1, approx = new Array(k).fill(0);
    pkg.ecsw.indices.forEach((e, n) => {
        const { f_e } = s.calculateElementContribution(patch, u, e), dofs = elementDofs(s, patch, e, nElemV);
        dofs.forEach((g, r) => { for (let c = 0; c < k; c++) approx[c] += pkg.ecsw.weights[n] * Phi[g][c] * f_e[r]; });
    });
    const nElem = ([...new Set(patch.U)].length - 1) * nElemV;
    return { pkg, dofs: app.dyn.dofs, nElem, alpha: app.dyn.alpha, ecswForceErr: relL2(approx, exact), uStatic650: Array.from(u) };
}
function elementDofs(s, patch, e, nElemV) {   // same rule as 4.1b getElementDofs
    const uu = [...new Set(patch.U)], vv = [...new Set(patch.V)], i = Math.floor(e / nElemV), j = e % nElemV;
    const um = (uu[i] + uu[i + 1]) / 2, vm = (vv[j] + vv[j + 1]) / 2;
    const { activeIndices } = s.getBParametric(patch, um, vm, s.engine.getSurfaceDerivatives(patch, um, vm));
    return activeIndices.flatMap(a => [2 * a, 2 * a + 1]);
}

if (process.env.STAGE === 'train') {
    quietlyAsync(() => trainStage(process.env.REFINE ? JSON.parse(process.env.REFINE) : null))
        .then(r => process.stdout.write('PKG ' + JSON.stringify(r) + '\n'));
    return;
}

// ── Stage 2: run the package in the 4.1b page and compare with the full model ──────────────────────────────
const trained = {};
function train(refine) {
    const key = JSON.stringify(refine);
    if (trained[key]) return trained[key];
    const r = spawnSync(process.execPath, [__filename], { env: { ...process.env, STAGE: 'train', REFINE: refine ? key : '' }, encoding: 'utf8', maxBuffer: 1 << 28, timeout: 900000 });
    const line = (r.stdout || '').split('\n').find(l => l.startsWith('PKG '));
    if (!line) throw new Error('4.1a training failed: ' + (r.stderr || '').split('\n').filter(Boolean).slice(-3).join(' | '));
    return (trained[key] = JSON.parse(line.slice(4)));
}

let online = null;
async function onlineRun(pkg, nSteps, dt = null) {
    if (!online) { loadPage('4.1b'); raf(); online = globalThis.app; }
    const app = online; app.isRunning = false; app.t = 0;
    await app.loadPackage(JSON.parse(JSON.stringify(pkg)));
    app.dt = dt || 0.01;
    const tip = [];
    for (let n = 0; n < nSteps; n++) { app.solveStep(app.t); app.t += app.dt; tip.push(app.rom.u[app.rom.u.length - 1]); }
    return { app, tip };
}
// Reference: the full nonlinear transient of the same setup (4.1b's own dynamics-core.js, Newmark), page step load 400 N
function fomTransient(app, alpha, nSteps) {
    const fom = new IGANonlinearSolver(app.engine); fom._debugMath = false;
    const dyn = new DynamicsSolver(app.patch, fom); dyn.alpha = alpha; dyn.assembleMass();
    const nU = app.patch.controlPoints.length, nV = app.patch.controlPoints[0].length, F = new Float64Array(dyn.dofs);
    for (let j = 0; j < nV; j++) F[((nU - 1) * nV + j) * 2 + 1] = -400 * (app.patch.V[j + app.patch.q + 1] - app.patch.V[j]) / (app.patch.q + 1);
    return (async () => { const tip = []; for (let n = 0; n < nSteps; n++) { await dyn.solveStep(app.dt, F); tip.push(dyn.u[dyn.dofs - 1]); } return tip; })();
}

const H2 = { h: 2, p: 2 };
test('4.1a-package-mesh-matches-basis', {
    pages: '4.1a → 4.1b', what: "Page defaults: number of rows of the exported basis Φ vs dofs of the mesh the package tells 4.1b to build (package.mesh)",
    reference: 'they must be equal, or 4.1b reads the wrong rows of Φ', limit: 0, unit: 'dofs',
}, () => {
    const t = train(null), rows = t.pkg.phi.length, m = t.pkg.mesh;
    if (!online) { loadPage('4.1b'); raf(); online = globalThis.app; }
    const pre = new NURBSPresetsProbe().dofs(m);
    return { value: Math.abs(rows - pre), detail: `Φ has ${rows} rows (trained on ${t.dofs} dofs, ${t.nElem} element(s)); package.mesh = {h: ${m.h}, p: ${m.p}} gives ${pre} dofs` + (rows !== pre ? ': the basis was trained on a different mesh from the one the package describes (check that OfflineLab.init() applies the h/p inputs)' : '') };
});

test('4.1a-ecsw-reduced-force-unseen-state', {
    pages: '4.1a (shared phase-3 ECSWEngine)', what: 'Trained on h = 2, p = 2 (sliders moved): Σ w_e Φ_eᵀ f_e(u) vs Φᵀ f_int(u) at the static state for 650 N (not a training load)',
    reference: 'exact reduced internal force with the same basis', limit: 0.02, unit: 'rel. L2',
}, () => { const t = train(H2); return { value: t.ecswForceErr, detail: `${t.pkg.ecsw.indices.length} / ${t.nElem} elements, k = ${t.pkg.k}` }; });

test('4.1b-online-vs-fom-static', {
    pages: '4.1b', what: 'Package from h = 2, p = 2: online ROM under the page default step load 400 N, run until the damped motion has settled (dt = 0.1 s, 60 s)',
    reference: 'full nonlinear static solve at 400 N (the state the damped response settles on)', limit: 0.02, unit: 'rel. tip',
}, async () => {
    const t = train(H2), { app, tip } = await onlineRun(t.pkg, 600, 0.1);
    const fom = new IGANonlinearSolver(app.engine); fom._debugMath = false;
    const nU = app.patch.controlPoints.length, nV = app.patch.controlPoints[0].length, loads = [];
    for (let j = 0; j < nV; j++) loads.push({ type: 'nodal', i: nU - 1, j, fx: 0, fy: -400 * (app.patch.V[j + app.patch.q + 1] - app.patch.V[j]) / (app.patch.q + 1) });
    const u = fom.solveNonlinear(app.patch, Array.from({ length: nV }, (_, j) => ({ i: 0, j, axis: 'both', value: 0 })), loads, { iterations: 30, steps: 10, tolerance: 1e-10 }).u;
    const ref = u[u.length - 1], y = tip[tip.length - 1];
    return { value: Math.abs(y / ref - 1), detail: `ROM ${y.toFixed(5)} vs full ${ref.toFixed(5)}` };
});

test('4.1b-online-vs-fom-transient', {
    pages: '4.1b', what: 'Same package: online tip history over the first 2 s (page dt = 0.01, step 400 N)',
    reference: 'full nonlinear Newmark transient with the damping the package was trained with (α of 4.1a)', limit: 0.05, unit: 'rel. L2 of the tip history',
}, async () => {
    const t = train(H2), { app, tip } = await onlineRun(t.pkg, 200), ref = await fomTransient(app, t.alpha, 200);
    return { value: relL2(tip, ref), detail: `tip at t = 0.5 s: ROM ${tip[49].toFixed(4)} vs full ${ref[49].toFixed(4)}; at 2 s: ${tip[199].toFixed(4)} vs ${ref[199].toFixed(4)}` };
});

class NURBSPresetsProbe { dofs(m) { const e = new NURBS2D(), p = NURBSPresets.generateCantilever(); RefineUtils.apply(e, p, { h: m.h, p: m.p }); return p.controlPoints.length * p.controlPoints[0].length * 2; } }

report();
