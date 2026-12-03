// Phase 4.0 / 4.2 (nonlinear transient FOM): the shared Newmark solver DynamicsSolver (shared/phase-4/dynamics-core.js)
// on the page setups. 4.0: cantilever 10 × 2, p = 2, h = 2, tip shear. 4.2: Turek CSM beam 0.35 × 0.02 under gravity.
const { loadClassic, test, report, solveDense } = require('./lib/harness');
const { pageDefaults } = require('./lib/page-app');

loadClassic(['app/shared/iga/nurbs-2d.js', 'app/shared/iga/nurbs-presets.js', 'app/shared/iga/refine-utils.js',
    'app/shared/iga/iga-solver-2d.js', 'app/shared/iga/iga-nonlinear.js', 'app/shared/phase-4/dynamics-core.js']);
const engine = new NURBS2D();
const d40 = pageDefaults('4.0'), d42 = pageDefaults('4.2');

// Page setups, built the way app-core-40.js / app-core-42.js build them.
function setup40({ E = +d40['input-young'], nu = +d40['input-poisson'], rho = +d40['input-rho'] } = {}) {
    const patch = NURBSPresets.generateCantilever();
    RefineUtils.apply(engine, patch, { h: +d40['input-h'], p: +d40['input-p'] });
    const fom = new IGANonlinearSolver(engine); fom._debugMath = false; fom.E = E; fom.nu = nu;
    const dyn = new DynamicsSolver(patch, fom); dyn.rho = rho; dyn.assembleMass();
    const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length;
    const tipForce = (mag) => {      // app-core-40.js: ∫N_j dη weights on the tip edge
        const F = new Float64Array(dyn.dofs);
        for (let j = 0; j < nV; j++) F[((nU - 1) * nV + j) * 2 + 1] = -mag * (patch.V[j + patch.q + 1] - patch.V[j]) / (patch.q + 1);
        return F;
    };
    return { patch, fom, dyn, nU, nV, tipForce };
}
function setup42({ E = +d42['input-young'], nu = +d42['input-poisson'], rho = +d42['input-rho'] } = {}) {
    const patch = NURBSPresets.generateRectangle(0.35, 0.02);
    RefineUtils.apply(engine, patch, { h: +d42['input-h'], p: +d42['input-p'] });
    const fom = new IGANonlinearSolver(engine); fom._debugMath = false; fom.E = E; fom.nu = nu; fom.analysisType = 'plane-strain';
    const dyn = new DynamicsSolver(patch, fom); dyn.rho = rho; dyn.assembleMass();
    return { patch, fom, dyn, nU: patch.controlPoints.length, nV: patch.controlPoints[0].length };
}
const clampBCs = (nV) => Array.from({ length: nV }, (_, j) => ({ i: 0, j, axis: 'both', value: 0 }));
// Static nonlinear solve with an arbitrary nodal force vector (the steady state a damped transient must reach).
function staticSolve(s, F, steps = 10) {
    const loads = [];
    for (let k = 0; k < F.length; k += 2) if (F[k] || F[k + 1]) { const n = k / 2; loads.push({ type: 'nodal', i: Math.floor(n / s.nV), j: n % s.nV, fx: F[k], fy: F[k + 1] }); }
    return s.fom.solveNonlinear(s.patch, clampBCs(s.nV), loads, { iterations: 30, steps, tolerance: 1e-10 }).u;
}
const tipTopY = (u) => u[u.length - 1];
const cross = (ys) => { const mid = (Math.min(...ys.map(p => p.y)) + Math.max(...ys.map(p => p.y))) / 2, c = []; for (let i = 1; i < ys.length; i++) if (ys[i - 1].y > mid && ys[i].y <= mid) c.push(ys[i].t); return c; };      // what the pages display (top corner of the tip)
async function run(s, F, dt, nSteps, onStep) { for (let n = 1; n <= nSteps; n++) { const F_ = typeof F === 'function' ? F(n * dt) : F; const r = await s.dyn.solveStep(dt, F_); if (onStep) onStep(n * dt, s.dyn.u, r); } }

// Lowest eigenpair of K x = ω² M x on the free dofs (inverse iteration), independent of the time integrator.
function firstMode(s) {
    const K = s.fom.calculateTangentStiffness(s.patch, new Float64Array(s.dyn.dofs)), M = s.dyn.M;
    const free = []; for (let d = 0; d < s.dyn.dofs; d++) if (Math.floor(d / 2 / s.nV) !== 0) free.push(d);
    const Kf = free.map(i => free.map(j => K[i][j])), Mf = free.map(i => free.map(j => M[i][j]));
    let x = free.map((_, k) => 1 + k / free.length);
    for (let it = 0; it < 60; it++) { const y = Mf.map(r => r.reduce((a, m, j) => a + m * x[j], 0)); x = Array.from(solveDense(Kf, y)); const n = Math.hypot(...x); x = x.map(v => v / n); }
    const q = (A) => x.reduce((a, xi, i) => a + xi * A[i].reduce((b, v, j) => b + v * x[j], 0), 0);
    return Math.sqrt(q(Kf) / q(Mf));
}

// ── Mass matrix ────────────────────────────────────────────────────────────────────────────────────────
test('4.x-mass-matrix-total-mass', {
    pages: '4.0, 4.2 (DynamicsSolver.assembleMass)', what: '4.0 page mesh: sum of all M entries / 2 (one per direction)',
    reference: 'ρ · area · thickness = 1000 · 10 · 2', limit: 1e-6, unit: 'rel',
}, () => {
    const s = setup40(); let sum = 0; for (const row of s.dyn.M) for (const v of row) sum += v;
    const exact = s.dyn.rho * 10 * 2; return { value: Math.abs(sum / 2 / exact - 1), detail: `${(sum / 2).toFixed(4)} vs ${exact}` };
});

// ── 4.0: time integration ──────────────────────────────────────────────────────────────────────────────
test('4.0-undamped-step-period-vs-eigenperiod', {
    pages: '4.0, 4.2', what: '4.0 page mesh, undamped (α = β = 0), 1 N step load (tip/L ≈ 5e-4, linear range), dt = T₁/100: period of the tip response',
    reference: 'first eigenperiod of the same mesh, T₁ = 2π/ω₁ from K x = ω² M x (Newmark average acceleration elongates it by ≈ (ω dt)²/12 = 0.03%)', limit: 0.01, unit: 'rel',
}, async () => {
    const s = setup40(); s.dyn.alpha = 0; s.dyn.betaR = 0;
    const w1 = firstMode(s), T1 = 2 * Math.PI / w1, dt = T1 / 100;
    const ys = []; await run(s, s.tipForce(1), dt, 260, (t, u) => ys.push({ t, y: tipTopY(u) }));
    const ups = cross(ys), T = (ups[ups.length - 1] - ups[0]) / (ups.length - 1);
    return { value: Math.abs(T / T1 - 1), detail: `measured ${T.toFixed(3)} s vs eigenperiod ${T1.toFixed(3)} s (${ups.length} crossings)` };
});

test('4.0-undamped-step-amplification', {
    pages: '4.0, 4.2', what: 'Same run: peak tip deflection of the undamped step response / static deflection under the same load',
    reference: 'dynamic amplification factor 2 for a suddenly applied constant load (higher modes lower the tip peak slightly)', limit: 0.05, unit: 'rel',
}, async () => {
    const s = setup40(); s.dyn.alpha = 0; s.dyn.betaR = 0;
    const F = s.tipForce(1), uStatic = tipTopY(staticSolve(s, F, 1)), dt = 2 * Math.PI / firstMode(s) / 100;
    let peak = 0; await run(s, F, dt, 120, (t, u) => { peak = Math.min(peak, tipTopY(u)); });
    const daf = peak / uStatic; return { value: Math.abs(daf / 2 - 1), detail: `DAF ${daf.toFixed(4)}` };
});

test('4.x-small-amplitude-response-is-linear', {
    pages: '4.0, 4.1a, 4.1b, 4.2 (DynamicsSolver.solveStep)', what: 'Undamped step response to a 1 mN tip load, scaled by 1000, vs the response to 1 N (both in the linear range), 120 steps',
    reference: 'linearity: the scaled responses must coincide (fails if Newton stops on an absolute tolerance before updating v and a)', limit: 0.01, unit: 'rel. L2 of the tip history',
}, async () => {
    const hist = async (mag) => { const s = setup40(); s.dyn.alpha = 0; s.dyn.betaR = 0; const ys = []; let its = 0;
        await run(s, s.tipForce(mag), 0.3, 120, (t, u, r) => { ys.push(tipTopY(u) / mag); its += r.iters; }); return { ys, its: its / 120 }; };
    const a = await hist(1e-3), b = await hist(1);
    let n = 0, d = 0; a.ys.forEach((y, i) => { n += (y - b.ys[i]) ** 2; d += b.ys[i] ** 2; });
    const pa = Math.min(...a.ys), pb = Math.min(...b.ys);
    return { value: Math.sqrt(n / d), detail: `peak per newton ${pa.toExponential(3)} (1 mN) vs ${pb.toExponential(3)} (1 N); Newton iterations per step ${a.its.toFixed(1)} vs ${b.its.toFixed(1)}` + (Math.sqrt(n / d) > 0.01 ? ': check the solveStep convergence test (an absolute |du| tolerance stops small motions early) and that v, a are rebuilt from the final u' : '') };
});

test('4.0-damped-response-settles-on-static', {
    pages: '4.0', what: 'Page defaults (F0 = 400 step, α = 0.5, E = 1e5, ρ = 1000; large deflection), run until settled (dt = 0.5 s, 400 steps)',
    reference: 'static nonlinear solve with the same tip force', limit: 0.002, unit: 'rel',
}, async () => {
    const s = setup40(); s.dyn.alpha = +d40['input-alpha']; s.dyn.betaR = +d40['input-beta'];
    const F = s.tipForce(+d40['input-f0']), uStatic = tipTopY(staticSolve(s, F));
    await run(s, F, 0.5, 400);
    const y = tipTopY(s.dyn.u); return { value: Math.abs(y / uStatic - 1), detail: `transient ${y.toFixed(5)} vs static ${uStatic.toFixed(5)} (tip / L = ${(-uStatic / 10).toFixed(2)})` };
});

// ── 4.2: Turek–Hron CSM benchmarks (beam 0.35 × 0.02, E = 1.4e6, ν = 0.4, ρ = 1000, g = 2, plane strain) ──
const CSM1 = -66.10e-3, CSM3 = { mean: -63.607e-3, amp: 65.160e-3, f: 1.0995 };
test('4.2-csm1-static-at-page-defaults', {
    pages: '4.2', what: 'Steady state at the page defaults (ρ = 1100, g = −2, p = 2, h = 2): static nonlinear solve with the page body force, tip y',
    reference: 'Turek & Hron CSM1: u_y(A) = −66.10 mm (with ρ = 1000)', limit: 0.02, unit: 'rel',
}, () => {
    const s = setup42(), y = tipTopY(staticSolve(s, s.fom.calculateBodyForces(s.patch, s.dyn.rho, 0, +d42['input-gravity'])));
    const s1 = setup42({ rho: 1000 }), y1 = tipTopY(staticSolve(s1, s1.fom.calculateBodyForces(s1.patch, 1000, 0, -2)));
    return { value: Math.abs(y / CSM1 - 1), detail: `page defaults ${(y * 1e3).toFixed(2)} mm; with the benchmark density ρ = 1000 on the same mesh: ${(y1 * 1e3).toFixed(2)} mm (${(100 * Math.abs(y1 / CSM1 - 1)).toFixed(1)}%): the default mesh is too stiff and ρ = 1100 hides it` };
});

test('4.2-csm1-refined-mesh-vs-turek', {
    pages: '4.2 (solver)', what: 'CSM1 steady state with the benchmark density ρ = 1000 on a refined mesh (p = 4, h = 4, 20 × 20 control points)',
    reference: 'Turek & Hron CSM1: u_y(A) = −66.10 mm', limit: 0.01, unit: 'rel',
}, () => {
    const patch = NURBSPresets.generateRectangle(0.35, 0.02); RefineUtils.apply(engine, patch, { h: 4, p: 4 });
    const fom = new IGANonlinearSolver(engine); fom._debugMath = false; fom.E = 1.4e6; fom.nu = 0.4; fom.analysisType = 'plane-strain';
    const s = { patch, fom, nV: patch.controlPoints[0].length };
    const y = tipTopY(staticSolve(s, fom.calculateBodyForces(patch, 1000, 0, -2)));
    return { value: Math.abs(y / CSM1 - 1), detail: `${(y * 1e3).toFixed(2)} mm (p2 h2 → p3 h4 → p4 h4: −59.18 → −65.40 → −65.61 mm, converging)` };
});

test('4.2-csm3-transient-vs-turek', {
    pages: '4.2', what: 'CSM3: ρ = 1000, g = −2 applied at t = 0, undamped (α = β = 0), page dt = 0.005, page mesh, 3 s: tip y oscillation',
    reference: 'Turek & Hron CSM3: u_y = −63.607 ± 65.160 mm at 1.0995 Hz', limit: 0.03, unit: 'rel (worst of mean, amplitude, frequency)',
}, async () => {
    const s = setup42({ rho: 1000 }); s.dyn.alpha = 0; s.dyn.betaR = 0;
    const F = s.fom.calculateBodyForces(s.patch, 1000, 0, -2), ys = [];
    await run(s, F, 0.005, 600, (t, u) => ys.push({ t, y: tipTopY(u) }));
    const mins = []; for (let i = 1; i < ys.length - 1; i++) if (ys[i].y < ys[i - 1].y && ys[i].y <= ys[i + 1].y) mins.push(ys[i]);
    const lo = Math.min(...ys.map(p => p.y)), hi = Math.max(...ys.map(p => p.y)), mean = (lo + hi) / 2, amp = (hi - lo) / 2;
    const f = mins.length > 1 ? (mins.length - 1) / (mins[mins.length - 1].t - mins[0].t) : NaN;
    const errs = [Math.abs(mean / CSM3.mean - 1), Math.abs(amp / CSM3.amp - 1), Math.abs(f / CSM3.f - 1)];
    return { value: Math.max(...errs), detail: `mean ${(mean * 1e3).toFixed(2)} mm, amplitude ${(amp * 1e3).toFixed(2)} mm, frequency ${f.toFixed(4)} Hz` };
});

report();
