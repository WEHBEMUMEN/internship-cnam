// Phase 6 / 6a (3D cantilever, shared Solver3D in app/shared/phase-6): the full model against beam theory, and the
// POD-Galerkin and ECSW reduced models against the full model. Page default meshes: 10 × 5 × 5 (6) and 20 × 5 × 5 (6a) quadratic elements.
const { loadClassic, test, report, relL2, quietly } = require('./lib/harness');
loadClassic(['app/shared/phase-6/geometry-factory-3d.js', 'app/shared/phase-6/solver-3d.js']);

const MESH = [10, 5, 5], MESH_6A = [20, 5, 5];
const make = (notch, mesh = MESH) => new Solver3D(GeometryFactory3D.createCantileverBeam(...mesh), { notch });
const tip = (s) => { const f = s._loadVector('tipY'); return f.reduce((a, x, i) => a + x * s.uFull[i], 0) / s.P; };   // load-weighted end deflection

test('6-fom-vs-timoshenko', {
    pages: '6, 6a (no notch)', what: 'Page default beam L = 10, H = W = 2, E = 210 000, ν = 0.3, end shear P = 400 N: load-weighted end deflection',
    reference: 'Timoshenko beam, shear coefficient 10(1+ν)/(12+11ν) (the fully clamped 3D root adds a little stiffness)', limit: 0.03, unit: 'rel',
}, () => {
    const s = make(false); quietly(() => s.solveFOM());
    const L = 10, H = 2, W = 2, I = W * H ** 3 / 12, G = s.E / (2 * (1 + s.nu)), k = 10 * (1 + s.nu) / (12 + 11 * s.nu);
    const ref = s.P * L ** 3 / (3 * s.E * I) + s.P * L / (k * G * W * H), y = tip(s);
    return { value: Math.abs(y / ref - 1), detail: `${y.toFixed(5)} vs ${ref.toFixed(5)} (${s.nDofs} dofs)` };
});

test('6-fom-responds-to-stiffness', {
    pages: '6, 6a', what: 'Same model solved with E and 2E: ratio of the peak displacements',
    reference: 'linear elasticity: 2', limit: 1e-6, unit: 'rel',
}, () => {
    const s = make(false); quietly(() => s.solveFOM()); const a = Math.max(...s.uFull.map(Math.abs));
    s.E *= 2; quietly(() => s.solveFOM()); const b = Math.max(...s.uFull.map(Math.abs));
    return { value: Math.abs(a / b / 2 - 1), detail: `ratio ${(a / b).toFixed(6)}` };
});

let trained6 = null;
const page6 = () => trained6 || (trained6 = (() => { const s = make(false); quietly(() => s.trainECSW()); quietly(() => s.solveFOM()); return { s, fom: Float64Array.from(s.uFull) }; })());
for (const [mode, label] of [['rom', 'galerkin'], ['hyper_ecsw', 'ecsw']]) test(`6-${label}-vs-fom`, {
    pages: '6', what: `Page defaults (k = 4 modes from 6 load cases): page "${mode}" solve of the end-load case`,
    reference: 'page "fom" solve', limit: 0.02, unit: 'rel. L2',
}, () => {
    const { s, fom } = page6(); quietly(() => (mode === 'rom' ? s.solveROM() : s.solveHyperECSW()));
    return { value: relL2(s.uFull, fom), detail: `k = ${s.Phi.length}, ECSW ${s.ecswElements.length} / ${s.nElements} elements` };
});

test('6a-notch-softens-beam', {
    pages: '6a', what: 'Page mesh, notch at μ = 4.2: end deflection with depth r = 0.2 vs no notch (r = 0)',
    reference: 'removing material cannot stiffen the beam: ratio ≥ 1', limit: 0, unit: '1 − ratio (if > 0)',
}, () => {
    const s = make(true, MESH_6A), at = (r) => { s._mu = 4.2; s._r = r; quietly(() => s.solveFOM()); return tip(s); };
    const y0 = at(0), y1 = at(0.2);
    return { value: Math.max(0, 1 - y1 / y0), detail: `${y1.toFixed(4)} vs ${y0.toFixed(4)} (20 elements along the length; 10 lock on the 0.4-wide notch)` };
});

let trained6a = null;
const page6a = () => trained6a || (trained6a = (() => { const s = make(true, MESH_6A); quietly(() => s.trainECSW()); s._mu = 4.2; s._r = 0.55; quietly(() => s.solveFOM()); return { s, fom: Float64Array.from(s.uFull) }; })());
for (const [mode, label] of [['rom', 'galerkin'], ['hyper_ecsw', 'ecsw']]) test(`6a-${label}-vs-fom (unseen notch)`, {
    pages: '6a', what: `Trained on μ ∈ {2.5, 5, 7.5} × r ∈ {0, 0.4, 0.8} (k = 4): page "${mode}" solve at μ = 4.2, r = 0.55`,
    reference: 'page "fom" solve, same notch', limit: 0.05, unit: 'rel. L2',
}, () => {
    const { s, fom } = page6a(); quietly(() => (mode === 'rom' ? s.solveROM() : s.solveHyperECSW()));
    const c = s.Phi.map(ph => ph.reduce((a, x, n) => a + x * fom[n], 0)), proj = new Float64Array(fom.length);
    s.Phi.forEach((ph, i) => ph.forEach((x, n) => { proj[n] += c[i] * x; }));
    return { value: relL2(s.uFull, fom), detail: `projection of the full answer onto the basis ${(100 * relL2(proj, fom)).toFixed(2)}%; ECSW ${s.ecswElements.length} / ${s.nElements} elements. The notch moves a localised strain: no training snapshot has it near μ = 4.2, and Galerkin (optimal in energy) gives up L2 accuracy there` };
});

report();
