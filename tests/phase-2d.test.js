// Phase 2D.1–2D.3: linear POD ROM of the plate with a hole with the affine split K(E, ν) = E/(1−ν²) (K1 + ν K2).
// Offline: 2C.1 snapshots → 2D.1/2D.2 SVD and "Project Operators" → 2D.3 online solve.
const { loadClassic, test, report, relL2, solveDense } = require('./lib/harness');
const { pod, project, expand, reduceVec } = require('./lib/rom');

loadClassic(['app/shared/iga/nurbs-2d.js', 'app/shared/iga/nurbs-presets.js', 'app/shared/iga/refine-utils.js', 'app/shared/iga/iga-solver-2d.js']);
const engine = new NURBS2D();
const clone = (p) => JSON.parse(JSON.stringify(p));

function plateFOM(E, nu) {
    const patch = RefineUtils.apply(engine, clone(NURBSPresets.generatePlateWithHole(1, 4)), { h: 0, p: 2 });   // 2C.1 defaults
    const s = new IGA2DSolver(engine); s.E = E; s.nu = nu;
    const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length, bcs = [];
    for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'y', value: 0 });
    for (let j = 0; j < nV; j++) bcs.push({ i: nU - 1, j, axis: 'x', value: 0 });
    const F = s.calculateNodalTraction(patch, 100, 'right'), loads = [];
    for (let k = 0; k < F.length; k++) if (F[k] !== 0) {
        const node = Math.floor(k / 2), a = Math.floor(node / nV), b = node % nV;
        loads.push(k % 2 ? { i: a, j: b, fx: 0, fy: F[k] } : { i: a, j: b, fx: F[k], fy: 0 });
    }
    return { s, patch, F, u: s.solve(patch, bcs, loads) };
}

// 2C.1 samples E ∈ [100, 500] GPa (×1000 → MPa), ν ∈ [0.05, 0.48] at load 100; a deterministic spread here.
const TRAIN = [[100e3, 0.05], [200e3, 0.15], [300e3, 0.25], [400e3, 0.35], [500e3, 0.45], [150e3, 0.40], [450e3, 0.10], [250e3, 0.48]];
const TEST = [[300e3, 0.20], [120e3, 0.45], [480e3, 0.33]];   // not in TRAIN
let _phi = null;
const basis = () => _phi || (_phi = pod(TRAIN.map(([E, nu]) => plateFOM(E, nu).u), 6).modes);

function romPipeline(useIntendedSplit) {
    const Phi = basis();
    const { s, patch, F } = plateFOM(2e5, 0.3);   // solver state when "Project Operators" is pressed
    let K1, K2, Kp;
    if (!useIntendedSplit) {
        // exactly the calls in 2D.2 projectOperators()
        const K_main = s.assembleStiffness(patch, 1.0, 0.0);
        const K_nu = s.assembleStiffness(patch, 1.0, 0.3);
        K1 = K_main;
        K2 = K_main.map((r, i) => r.map((v, j) => (K_nu[i][j] * (1 - 0.3 * 0.3) - v) / 0.3));
        Kp = s.assembleStiffness(patch, 0, 0);
        s.applyPenaltyConstraints(Kp, patch);
    } else {
        // what the comments in projectOperators() intend: K at E = 1, ν = 0 and ν = 0.3, and a pure penalty matrix
        s.E = 1; s.nu = 0; const K_main = s.assembleStiffness(patch);
        s.nu = 0.3; const K_nu = s.assembleStiffness(patch);
        K1 = K_main;
        K2 = K_main.map((r, i) => r.map((v, j) => (K_nu[i][j] * (1 - 0.3 * 0.3) - v) / 0.3));
        Kp = K_main.map(r => new Float64Array(r.length));
        s.applyPenaltyConstraints(Kp, patch);
    }
    const K1r = project(K1, Phi), K2r = project(K2, Phi), Kpr = project(Kp, Phi);
    for (let a = 0; a < K1r.length; a++) for (let b = 0; b < K1r.length; b++) K1r[a][b] += Kpr[a][b];
    const Fr = reduceVec(Phi, F);
    // 2D.3 updateOnline(): Kr = E/(1−ν²) (K1 + ν K2), load factor 1
    let worst = 0; const d = [];
    for (const [E, nu] of TEST) {
        const fac = E / (1 - nu * nu);
        const Kr = K1r.map((r, a) => r.map((v, b) => fac * (v + nu * K2r[a][b])));
        const e = relL2(expand(Phi, solveDense(Kr, Fr)), plateFOM(E, nu).u);
        worst = Math.max(worst, e);
        d.push(`E=${E / 1e3}GPa ν=${nu}: ${(100 * e).toFixed(2)}%`);
    }
    return { value: worst, detail: d.join(', ') };
}

test('2D-rom-online-vs-fom (page projection)', {
    pages: '2D.2 (Project Operators) → 2D.3 (online solver)',
    what: "POD ROM (6 modes) online at 3 unseen (E, ν), with the page's offline projection reproduced exactly",
    reference: 'full IGA solve at the same (E, ν)', limit: 0.01, unit: 'rel. L2 (worst case)',
}, () => romPipeline(false));

test('2D-rom-online-vs-fom (intended split, control)', {
    pages: '2D.2 → 2D.3', what: 'Same pipeline with K1/K2 evaluated at E = 1, ν = 0 / 0.3 and a pure penalty matrix',
    reference: 'full IGA solve', limit: 0.01, unit: 'rel. L2 (worst case)',
}, () => romPipeline(true));

test('2D.1-pod-projection-error', {
    pages: '2D.1, 2D.2 (validation: snapshot reconstruction)', what: 'Best possible error of the 6-mode POD basis on the unseen (E, ν)',
    reference: 'projection of the full solution onto the basis', limit: 0.001, unit: 'rel. L2 (worst case)',
}, () => {
    const Phi = basis(); let worst = 0;
    for (const [E, nu] of TEST) { const u = plateFOM(E, nu).u; worst = Math.max(worst, relL2(expand(Phi, reduceVec(Phi, u)), u)); }
    return { value: worst };
});

report();
