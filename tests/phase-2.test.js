// Phase 2: 2D NURBS geometry and refinement (2.0–2.5), linear IGA elasticity (2B.1, 2B.2), nonlinear snapshots (2C, 2C.1).
const { loadClassic, test, report, relL2, maxRel, quietly } = require('./lib/harness');
const ref = require('./lib/references');

loadClassic(['app/shared/iga/nurbs-2d.js', 'app/shared/iga/nurbs-presets.js', 'app/shared/iga/refine-utils.js', 'app/shared/iga/iga-solver-2d.js']);
const engine = new NURBS2D();
const clone = (p) => JSON.parse(JSON.stringify(p));
const grid = (n) => { const a = []; for (let i = 0; i <= n; i++) for (let j = 0; j <= n; j++) a.push([Math.min(i / n, 1 - 1e-9), Math.min(j / n, 1 - 1e-9)]); return a; };
const cross = (a, b) => ({ x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x });

// ── Geometry (2.1–2.5) ────────────────────────────────────────────────────────────────────────────
test('2.4-sphere-radius', {
    pages: '2.4, 2.5', what: 'NURBS sphere preset: distance of surface points from the centre', reference: 'R = 15 exactly',
    limit: 1e-9, unit: 'max |r − R| / R',
}, () => {
    const s = NURBSPresets.generateSphere();
    let e = 0; for (const [u, v] of grid(40)) { const p = engine.getSurfaceState(s, u, v).position; e = Math.max(e, Math.abs(Math.hypot(p.x, p.y, p.z || 0) - 15) / 15); }
    return { value: e };
});

test('2.5-sphere-area-from-jacobian', {
    pages: '2.5', what: 'Surface area integrated with the differential area |S_u × S_v| (Gauss 6×6 per element)',
    reference: '4πR² (R = 15)', limit: 1e-6, unit: 'rel',
}, () => {
    const s = NURBSPresets.generateSphere();
    const g = [-0.9324695142, -0.6612093865, -0.2386191861, 0.2386191861, 0.6612093865, 0.9324695142], w = [0.1713244924, 0.3607615730, 0.4679139346, 0.4679139346, 0.3607615730, 0.1713244924];
    const Uk = [...new Set(s.U)], Vk = [...new Set(s.V)];
    let A = 0;
    for (let a = 0; a < Uk.length - 1; a++) for (let b = 0; b < Vk.length - 1; b++) for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) {
        const u = (Uk[a] + Uk[a + 1]) / 2 + (Uk[a + 1] - Uk[a]) / 2 * g[i], v = (Vk[b] + Vk[b + 1]) / 2 + (Vk[b + 1] - Vk[b]) / 2 * g[j];
        const d = engine.getSurfaceDerivatives(s, u, v), n = cross(d.dU, d.dV);
        A += Math.hypot(n.x, n.y, n.z) * w[i] * w[j] * (Uk[a + 1] - Uk[a]) / 2 * (Vk[b + 1] - Vk[b]) / 2;
    }
    return { value: Math.abs(A / (4 * Math.PI * 225) - 1), detail: `A = ${A.toFixed(6)} vs ${(4 * Math.PI * 225).toFixed(6)}` };
});

for (const [name, make] of [['plate-with-hole', () => NURBSPresets.generatePlateWithHole(1, 4)], ['annulus', () => NURBSPresets.generateAnnulus(2, 4)], ['sheet', () => NURBSPresets.generateSheet()]]) {
    test(`2.x-refinement-preserves-geometry ${name}`, {
        pages: '2.2, 2.3, 2.4, 2B.2, 2C.1, 2D.x, 3.x', what: `RefineUtils p-elevation to 4 then 2 h-subdivisions on the ${name}`,
        reference: 'refinement must not move the surface', limit: 1e-9, unit: 'max point shift / size',
    }, () => {
        const a = make(), b = RefineUtils.apply(engine, clone(a), { p: 4, h: 2 });
        let e = 0, size = 0;
        for (const [u, v] of grid(30)) { const p = engine.getSurfaceState(a, u, v).position, q = engine.getSurfaceState(b, u, v).position; e = Math.max(e, Math.hypot(p.x - q.x, p.y - q.y, (p.z || 0) - (q.z || 0))); size = Math.max(size, Math.hypot(p.x, p.y)); }
        return { value: e / size, detail: `${a.controlPoints.length}×${a.controlPoints[0].length} → ${b.controlPoints.length}×${b.controlPoints[0].length} control points` };
    });
}

// ── Linear elasticity (IGA2DSolver) ──────────────────────────────────────────────────────────────
test('2B.1-stiffness-rigid-body-modes', {
    pages: '2B.1, 2B.2, 2C, 2D.x', what: 'Assembled K of the sheet: rigid translations and rotation produce no force; K symmetric',
    reference: 'K·u_rigid = 0, K = Kᵀ', limit: 1e-9, unit: '|K u_rigid| / (|K| |u|)',
}, () => {
    const s = new IGA2DSolver(engine), p = NURBSPresets.generateSheet();
    const K = s.assembleStiffness(p), n = K.length, nV = p.controlPoints[0].length;
    let kmax = 0, asym = 0; for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { kmax = Math.max(kmax, Math.abs(K[i][j])); asym = Math.max(asym, Math.abs(K[i][j] - K[j][i])); }
    let worst = asym / kmax; const d = [];
    for (const [nm, f] of [['tx', (c) => [1, 0]], ['ty', (c) => [0, 1]], ['rot', (c) => [-c.y / 15, c.x / 15]]]) {
        const u = new Float64Array(n);
        p.controlPoints.forEach((row, i) => row.forEach((c, j) => { const [a, b] = f(c); u[(i * nV + j) * 2] = a; u[(i * nV + j) * 2 + 1] = b; }));
        let r = 0, un = 0; for (let i = 0; i < n; i++) { let s2 = 0; for (let j = 0; j < n; j++) s2 += K[i][j] * u[j]; r = Math.max(r, Math.abs(s2)); un = Math.max(un, Math.abs(u[i])); }
        const e = r / (kmax * un); worst = Math.max(worst, e); d.push(`${nm} ${e.toExponential(1)}`);
    }
    return { value: worst, detail: d.join(', ') + `, asym ${(asym / kmax).toExponential(1)}` };
});

function cantilever(Solver, { L = 10, H = 1, p = 3, h = 3, P = 1, E = 2e5, nu = 0.3 }) {
    const patch = RefineUtils.apply(engine, NURBSPresets.generateCantilever(L, H), { p, h });
    const s = new Solver(engine); s.E = E; s.nu = nu; s.thickness = 1;
    const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length;
    const bcs = []; for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'both', value: 0 });
    // consistent shear traction τ(y) = 1.5 P/H (1 − (2y/H − 1)²) on x = L, integrated with the edge basis
    const loads = [], Vk = [...new Set(patch.V)], g = [-0.9061798459, -0.5384693101, 0, 0.5384693101, 0.9061798459], gw = [0.2369268851, 0.4786286705, 0.5688888889, 0.4786286705, 0.2369268851];
    const fy = new Float64Array(nV);
    for (let e = 0; e < Vk.length - 1; e++) for (let k = 0; k < 5; k++) {
        const v = (Vk[e] + Vk[e + 1]) / 2 + (Vk[e + 1] - Vk[e]) / 2 * g[k], wq = gw[k] * (Vk[e + 1] - Vk[e]) / 2;
        let W = 0; const N = []; for (let j = 0; j < nV; j++) { N[j] = engine.basis1D(j, patch.q, patch.V, v) * patch.weights[nU - 1][j]; W += N[j]; }
        let y = 0, dy = 0; for (let j = 0; j < nV; j++) y += N[j] / W * patch.controlPoints[nU - 1][j].y;
        const dv = 1e-6; let y2 = 0, W2 = 0; const N2 = []; for (let j = 0; j < nV; j++) { N2[j] = engine.basis1D(j, patch.q, patch.V, Math.min(v + dv, 1 - 1e-12)) * patch.weights[nU - 1][j]; W2 += N2[j]; } for (let j = 0; j < nV; j++) y2 += N2[j] / W2 * patch.controlPoints[nU - 1][j].y; dy = (y2 - y) / dv;
        const tau = 1.5 * P / H * (1 - (2 * y / H - 1) ** 2);
        for (let j = 0; j < nV; j++) fy[j] += N[j] / W * tau * dy * wq;
    }
    for (let j = 0; j < nV; j++) loads.push({ type: 'nodal', i: nU - 1, j, fx: 0, fy: -fy[j] });
    return { s, patch, bcs, loads, nU, nV };
}
const tipV = (u, nU, nV) => { let v = 0; for (let j = 0; j < nV; j++) v += u[((nU - 1) * nV + j) * 2 + 1]; return v / nV; };

test('2B-cantilever-vs-timoshenko', {
    pages: '2B.1, 2B.2, 2C, 2D.x (IGA2DSolver)', what: 'Linear cantilever L = 10, H = 1, plane stress, p = 3, 8 elements along L',
    reference: 'Timoshenko tip deflection (shear included)', limit: 0.005, unit: 'rel',
}, () => {
    const { s, patch, bcs, loads, nU, nV } = cantilever(IGA2DSolver, {});
    const u = s.solve(patch, bcs, loads);
    const v = -tipV(u, nU, nV), exact = ref.timoshenkoTip({ P: 1, L: 10, H: 1, E: 2e5, nu: 0.3 });
    return { value: Math.abs(v / exact - 1), detail: `tip ${v.toExponential(5)} vs ${exact.toExponential(5)}` };
});

// ── 2B.2: plate with a hole vs Kirsch (page applies the exact Kirsch traction on the outer edges) ───
function plateWithHole(h, p, load = 100) {
    const patch = RefineUtils.apply(engine, clone(NURBSPresets.generatePlateWithHole(1, 4)), { h, p });
    const s = new IGA2DSolver(engine); s.E = 1e5; s.nu = 0.3;
    const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length;
    const bcs = [];
    for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'y', value: 0 });
    for (let j = 0; j < nV; j++) bcs.push({ i: nU - 1, j, axis: 'x', value: 0 });
    const F = s.calculateNodalTraction(patch, load, 'right'), loads = [];
    for (let k = 0; k < F.length; k++) if (F[k] !== 0) { const node = Math.floor(k / 2), a = Math.floor(node / nV), b = node % nV; loads.push(k % 2 ? { i: a, j: b, fx: 0, fy: F[k] } : { i: a, j: b, fx: F[k], fy: 0 }); }
    const u = s.solve(patch, bcs, loads);
    return { s, patch, u, load };
}
function kirschError(h, p) {
    const { s, patch, u, load } = plateWithHole(h, p);
    // σxx at the top of the hole (x = 0, y = 1): Kirsch gives 3σ. Find the parameter point closest to it.
    let best = null;
    for (const [a, b] of grid(200)) { const q = engine.getSurfaceState(patch, a, b).position; const d = Math.hypot(q.x, q.y - 1); if (!best || d < best.d) best = { d, a, b }; }
    const sTop = s.getNumericalStress(patch, u, best.a, best.b, s.E, s.nu).sxx;
    // field error over the plate (away from the degenerate corner)
    const num = [], ex = [];
    for (const [a, b] of grid(24)) { const q = engine.getSurfaceState(patch, a, b).position; const r = Math.hypot(q.x, q.y); if (r < 1.02 || q.x > 3.8 || q.y > 3.8) continue; num.push(s.getNumericalStress(patch, u, a, b, s.E, s.nu).sxx); ex.push(ref.kirsch(r, Math.atan2(q.y, q.x), 1, load).sxx); }
    return { scf: sTop / load, field: relL2(num, ex) };
}

test('2B.2-kirsch-page-default', {
    pages: '2B.2', what: 'Plate with hole, page default mesh (p = 2, h = 0), σxx at the top of the hole',
    reference: 'Kirsch: σxx = 3σ', limit: 0.15, unit: 'rel error of the stress concentration',
}, () => { const r = kirschError(0, 2); return { value: Math.abs(r.scf / 3 - 1), detail: `SCF ${r.scf.toFixed(3)} (exact 3), field σxx L2 error ${(100 * r.field).toFixed(1)}%` }; });

test('2B.2-kirsch-refined', {
    pages: '2B.2', what: 'Plate with hole, refined (p = 3, h = 3): σxx at the hole and over the field',
    reference: 'Kirsch: σxx = 3σ at the hole', limit: 0.02, unit: 'rel error of the stress concentration',
}, () => { const r = kirschError(3, 3); return { value: Math.abs(r.scf / 3 - 1), detail: `SCF ${r.scf.toFixed(4)}, field σxx L2 error ${(100 * r.field).toFixed(2)}%` }; });

// ── 2C / 2C.1: nonlinear snapshot solver vs the elastica (ratio cancels shear) ────────────────────
function nlRatio(Solver, label) {
    const L = 10, H = 0.2, E = 2e5, nu = 0.3, I = H ** 3 / 12;
    const P = 0.68 * E * I / L ** 2;   // α = PL²/EI = 0.68 → large rotation, small strain
    const lin = cantilever(Solver, { L, H, P, E, nu, p: 3, h: 2 });
    const uLin = lin.s.solve(lin.patch, lin.bcs, lin.loads);
    const nl = cantilever(Solver, { L, H, P, E, nu, p: 3, h: 2 });
    const r = nl.s.solveNonlinear(nl.patch, nl.bcs, nl.loads, { iterations: 20, tolerance: 1e-9, steps: 4 });
    const ratio = tipV(r.u, nl.nU, nl.nV) / tipV(uLin, lin.nU, lin.nV);
    const e = ref.elastica(P, L, E * I), exactRatio = e.v / (P * L ** 3 / (3 * E * I));
    return { value: Math.abs(ratio / exactRatio - 1), detail: `${label}: NL/linear ${ratio.toFixed(4)} vs elastica ${exactRatio.toFixed(4)}` };
}
test('2C-nonlinear-vs-elastica (shared IGA2DSolver)', {
    pages: '2C, 2D.x (IGA2DSolver.solveNonlinear)', what: 'Slender cantilever L/H = 50, α = PL²/EI = 0.68: nonlinear/linear tip deflection',
    reference: 'exact elastica ratio (shear cancels in the ratio)', limit: 0.01, unit: 'rel',
}, () => nlRatio(IGA2DSolver, 'shared'));

test('2C.1-nonlinear-vs-elastica (page copy fom-solver.js)', {
    pages: '2C.1', what: "Same check on 2C.1's own copy of the solver (src/fom-solver.js)",
    reference: 'exact elastica ratio', limit: 0.01, unit: 'rel',
}, () => {
    const fs = require('fs'), vm = require('vm'), { abs } = require('./lib/harness');
    // The copy declares the same class names as the shared solver. Evaluate it inside a function scope
    // (with its own window/module) so it neither clashes with nor overwrites the shared globals.
    const code = fs.readFileSync(abs('app/simulations/iga-sim-2c1/src/fom-solver.js'), 'utf8');
    const Copy = vm.runInThisContext('(function (window, module) {\n' + code + '\n;return IGA2DSolver;\n})({}, undefined)');
    return nlRatio(Copy, '2C.1 copy');
});

report();
