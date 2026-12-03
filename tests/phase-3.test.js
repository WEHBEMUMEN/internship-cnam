// Phase 3 (solver level): the shared Total Lagrangian solver IGANonlinearSolver used by 3A, 3.2, 3.3, 3.4x, 3.5x, 4.x,
// and the page setups of 3A, 3.2 (plate with hole) and 3.3 (twisted annulus).
const { loadClassic, test, report, relL2, maxRel } = require('./lib/harness');
const ref = require('./lib/references');
const { cantileverSetup } = require('./lib/cantilever');

loadClassic(['app/shared/iga/nurbs-2d.js', 'app/shared/iga/nurbs-presets.js', 'app/shared/iga/refine-utils.js',
    'app/shared/iga/iga-solver-2d.js', 'app/shared/iga/iga-nonlinear.js', 'app/simulations/iga-sim-3.3/src/annulus-physics.js',
    'app/shared/phase-3/ecsw/ecsw-engine.js']);
const engine = new NURBS2D();
const clone = (p) => JSON.parse(JSON.stringify(p));
const nlSolver = (E = 2e5, nu = 0.3) => { const s = new IGANonlinearSolver(engine); s._debugMath = false; s.E = E; s.nu = nu; return s; };

// ── Formulation checks ─────────────────────────────────────────────────────────────────────────────
test('3-linear-cantilever-vs-timoshenko', {
    pages: '3A, 3.2, 3.4x, 3.5x, 4.x (IGANonlinearSolver)', what: 'Linear solve (isLinear), cantilever L = 10, H = 1, plane strain, p = 3, 8×8 elements',
    reference: 'Timoshenko tip deflection, plane strain (the fully clamped root adds ~0.3–0.5% stiffness)', limit: 0.01, unit: 'rel',
}, () => {
    const s = nlSolver(), c = cantileverSetup(engine, { L: 10, H: 1, P: 1 });
    const r = s.solveNonlinear(c.patch, c.bcs, c.loads, { iterations: 1, steps: 1, isLinear: true });
    const v = -c.tipV(r.u), exact = ref.timoshenkoTip({ P: 1, L: 10, H: 1, E: 2e5, nu: 0.3, planeStrain: true });
    return { value: Math.abs(v / exact - 1), detail: `tip ${v.toExponential(5)} vs ${exact.toExponential(5)}` };
});

test('3-nonlinear-cantilever-vs-elastica', {
    pages: '3A, 3.2, 3.4x, 3.5x, 4.x', what: 'Slender cantilever L/H = 50 at α = PL²/EI = 0.68 (large rotation, small strain), nonlinear / linear tip deflection',
    reference: 'exact elastica ratio (shear cancels)', limit: 0.01, unit: 'rel',
}, () => {
    const L = 10, H = 0.2, E = 2e5, I = H ** 3 / 12, P = 0.68 * E * I / L ** 2;
    const s = nlSolver(E), c = cantileverSetup(engine, { L, H, P, h: 2 });
    const lin = s.solveNonlinear(c.patch, c.bcs, c.loads, { iterations: 1, steps: 1, isLinear: true });
    const nl = s.solveNonlinear(c.patch, c.bcs, c.loads, { iterations: 20, steps: 4, tolerance: 1e-8 });
    const ratio = c.tipV(nl.u) / c.tipV(lin.u), e = ref.elastica(P, L, E * I), exact = e.v / (P * L ** 3 / (3 * E * I));
    return { value: Math.abs(ratio / exact - 1), detail: `NL/linear ${ratio.toFixed(4)} vs elastica ${exact.toFixed(4)}` };
});

test('3-tangent-vs-finite-differences', {
    pages: '3A, 3.2, 3.3, 3.4x, 3.5x, 4.x', what: 'Tangent stiffness K_t at a deformed state vs central differences of the internal force',
    reference: '∂f_int/∂u (consistent linearisation → quadratic Newton)', limit: 1e-6, unit: 'rel',
}, () => {
    const s = nlSolver(), c = cantileverSetup(engine, { L: 10, H: 1, P: 2000, h: 1 });
    const u = s.solveNonlinear(c.patch, c.bcs, c.loads, { iterations: 10, steps: 2 }).u;
    const K = s.calculateTangentStiffness(c.patch, u), n = u.length;
    const d = Float64Array.from({ length: n }, (_, i) => Math.sin(1.7 * i + 0.3)), h = 1e-6;
    const up = u.map((x, i) => x + h * d[i]), um = u.map((x, i) => x - h * d[i]);
    const fp = s.calculateInternalForce(c.patch, up), fm = s.calculateInternalForce(c.patch, um);
    const fd = Array.from({ length: n }, (_, i) => (fp[i] - fm[i]) / (2 * h));
    const Kd = Array.from({ length: n }, (_, i) => { let x = 0; for (let j = 0; j < n; j++) x += K[i][j] * d[j]; return x; });
    return { value: relL2(Kd, fd) };
});

// ── Element-level internal force (what every hyper-reduction samples) must add up to the global one ──
function elementSumVsGlobal(elementForce) {
    const s = nlSolver(); const c = cantileverSetup(engine, { L: 10, H: 1, P: 2000, h: 1 });
    const u = s.solveNonlinear(c.patch, c.bcs, c.loads, { iterations: 10, steps: 2 }).u;
    const global = s.calculateInternalForce(c.patch, u), sum = new Float64Array(u.length);
    const uu = [...new Set(c.patch.U)], vv = [...new Set(c.patch.V)];
    for (let i = 0; i < uu.length - 1; i++) for (let j = 0; j < vv.length - 1; j++) {
        const { f_e, dofs } = elementForce(s, c.patch, u, { i, j, e: i * (vv.length - 1) + j, uMin: uu[i], uMax: uu[i + 1], vMin: vv[j], vMax: vv[j + 1] });
        dofs.forEach((g, r) => { sum[g] += f_e[r]; });
    }
    const err = relL2(sum, global);
    return { value: err, detail: `solver is '${s.analysisType}' (the default)` + (err > 1e-6 ? '; the element routine uses a different constitutive matrix than the global assembly (check for getPlaneStressD() instead of getD())' : '') };
}
test('3-element-forces-sum-to-global (IGANonlinearSolver.calculateElementContribution)', {
    pages: '4.1b (online ECSW loop)', what: 'Sum over all elements of calculateElementContribution(u).f_e vs calculateInternalForce(u), deformed cantilever, default solver settings',
    reference: 'assembly identity: weights = 1 on every element must give the full force', limit: 1e-10, unit: 'rel. L2',
}, () => elementSumVsGlobal((s, patch, u, el) => {
    const { f_e } = s.calculateElementContribution(patch, u, el.e), um = (el.uMin + el.uMax) / 2, vm = (el.vMin + el.vMax) / 2;
    const { activeIndices } = s.getBParametric(patch, um, vm, s.engine.getSurfaceDerivatives(patch, um, vm));
    const r = { f_e, dofs: activeIndices.flatMap(a => [2 * a, 2 * a + 1]) }; return r;
}));
test('3-element-forces-sum-to-global (shared ECSWEngine)', {
    pages: '3.5c, 4.1a, 4.1b (shared/phase-3/ecsw/ecsw-engine.js); 3.4c and 3.5c have copies with the same line', what: 'Sum over all elements of ECSWEngine._assembleElementPhysics(u).f_e vs calculateInternalForce(u), same state',
    reference: 'assembly identity (ECSW training targets are built from these element forces)', limit: 1e-10, unit: 'rel. L2',
}, () => elementSumVsGlobal((s, patch, u, el) => {
    const r = new ECSWEngine()._assembleElementPhysics(s, patch, el, u, GaussQuadrature2D.getPoints(Math.max(patch.p, patch.q) + 1));
    return { f_e: r.f_e, dofs: Array.from(r.activeDofs || r.globalDofMap) };
}));

// ── 3A: page default cantilever (4×2 quadratic elements, P = 2×500 at the tip corners) ─────────────
test('3A-default-mesh-vs-timoshenko', {
    pages: '3A', what: 'Page default: L = 10, H = 2, p = 2, 4×2 elements, E = 2e5, ν = 0.3, 2×500 N at the tip corners, linear',
    reference: 'Timoshenko tip deflection (plane strain)', limit: 0.05, unit: 'rel',
}, () => {
    const L = 10, H = 2, nu_ = 6, nv = 4, cps = [], w = [];
    for (let i = 0; i < nu_; i++) { cps[i] = []; w[i] = []; for (let j = 0; j < nv; j++) { cps[i][j] = { x: i / (nu_ - 1) * L, y: j / (nv - 1) * H, z: 0 }; w[i][j] = 1; } }
    const patch = { p: 2, q: 2, U: [0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1], V: [0, 0, 0, 0.5, 1, 1, 1], controlPoints: cps, weights: w };
    const s = nlSolver(2e5, 0.3), bcs = [];
    for (let j = 0; j < nv; j++) bcs.push({ i: 0, j, axis: 'both', value: 0 });
    const loads = [{ type: 'nodal', i: nu_ - 1, j: nv - 1, fx: 0, fy: -500 }, { type: 'nodal', i: nu_ - 1, j: 0, fx: 0, fy: -500 }];
    const r = s.solveNonlinear(patch, bcs, loads, { iterations: 1, steps: 1, isLinear: true });
    let v = 0; for (let j = 0; j < nv; j++) v += r.u[((nu_ - 1) * nv + j) * 2 + 1]; v = -v / nv;
    const exact = ref.timoshenkoTip({ P: 1000, L, H, E: 2e5, nu: 0.3, planeStrain: true });
    return { value: Math.abs(v / exact - 1), detail: `tip ${v.toExponential(4)} vs ${exact.toExponential(4)} (coarse mesh; converges when refined)` };
});

// ── Plate with a hole in the nonlinear solver (3A, 3.2): compare with the linear solver of Phase 2 ──
test('3.2-plate-with-hole-matches-linear-solver', {
    pages: '3A, 3.2 (plate with hole)', what: 'IGANonlinearSolver (linear, plane stress) vs IGA2DSolver on the plate with a hole, Kirsch traction σ = 100',
    reference: 'IGA2DSolver (passes the Kirsch test in Phase 2)', limit: 0.01, unit: 'rel. L2 of displacements',
}, () => {
    const patch = RefineUtils.apply(engine, clone(NURBSPresets.generatePlateWithHole(1, 4)), { h: 1, p: 2 });
    const lin = new IGA2DSolver(engine); lin.E = 1e5; lin.nu = 0.3;
    const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length, bcs = [];
    for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'y', value: 0 });
    for (let j = 0; j < nV; j++) bcs.push({ i: nU - 1, j, axis: 'x', value: 0 });
    const F = lin.calculateNodalTraction(patch, 100, 'right'), loads = [];
    for (let k = 0; k < F.length; k += 2) if (F[k] || F[k + 1]) { const node = k / 2; loads.push({ type: 'nodal', i: Math.floor(node / nV), j: node % nV, fx: F[k], fy: F[k + 1] }); }
    const uRef = lin.solve(patch, bcs, loads);
    const s = nlSolver(1e5, 0.3); s.analysisType = 'plane-stress';
    const u = s.solveNonlinear(patch, bcs, loads, { iterations: 1, steps: 1, isLinear: true }).u;
    let dot = 0; for (let i = 0; i < u.length; i++) dot += u[i] * uRef[i];
    return { value: relL2(u, uRef), detail: dot < 0 ? 'displacements have the OPPOSITE sign: the preset has det J < 0 and the solver weights by det J (not |det J|)' : '' };
});

// ── 3.3: twisted / torqued annulus ─────────────────────────────────────────────────────────────────
const lab33 = () => new Lab33Physics(new NURBS2D(), nlSolver(1e5, 0.3));
test('3.3-twist-torque-vs-analytic', {
    pages: '3.3', what: 'Twist mode, θ = 1°: torque transmitted to the clamped inner edge', reference: 'linear annulus torsion T = 4πμφ/(1/Ri² − 1/Ro²)',
    limit: 0.005, unit: 'rel',
}, () => { const P = lab33(), r = P.solveTwist(1, 1), T = P.reactionTorque(r.u), Te = P.analyticTorque(1); return { value: Math.abs(T / Te - 1), detail: `${T.toExponential(4)} vs ${Te.toExponential(4)} N·mm` }; });

test('3.3-torque-rotation-vs-analytic', {
    pages: '3.3', what: 'Torque mode, M = 1e4 N·mm: outer-edge rotation (sign and size) and torque reaching the support',
    reference: 'φ = M/(4πμ)(1/Ri² − 1/Ro²), counter-clockwise', limit: 0.005, unit: 'rel',
}, () => {
    const P = lab33(), r = P.solveTorque(1e4, 1), mu = 1e5 / 2.6;
    const phi = P.outerRotationDeg(r.u), phiE = 1e4 / (4 * Math.PI * mu) * (1 / 4 - 1 / 16) * 180 / Math.PI, T = P.reactionTorque(r.u);
    return { value: Math.max(Math.abs(phi / phiE - 1), Math.abs(T / 1e4 - 1)), detail: `rotation ${phi.toFixed(5)}° vs ${phiE.toFixed(5)}°, support torque ${T.toExponential(4)}` };
});

test('3.3-torque-independent-of-load-steps', {
    pages: '3.3', what: 'Torque mode at M = 4e5: outer rotation with 1, 5 and 20 load steps', reference: 'converged answer must not depend on the step count',
    limit: 1e-4, unit: 'rel spread',
}, () => {
    const P = lab33(), rot = [1, 5, 20].map(n => P.outerRotationDeg(P.solveTorque(4e5, n).u));
    return { value: (Math.max(...rot) - Math.min(...rot)) / Math.abs(rot[0]), detail: rot.map(x => x.toFixed(4) + '°').join(', ') };
});

report();
