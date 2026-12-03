// Phase 1: 1D B-spline / NURBS basis, circle geometry and refinement, 1D IGA beam mechanics.
const { importESM, test, report, maxRel, relL2, solveDense } = require('./lib/harness');
const ref = require('./lib/references');

const openUniform = (p, ne) => { const U = []; for (let i = 0; i <= p; i++) U.push(0); for (let i = 1; i < ne; i++) U.push(i / ne); for (let i = 0; i <= p; i++) U.push(1); return U; };
const samples = (n = 201) => Array.from({ length: n }, (_, i) => Math.min(i / (n - 1), 1 - 1e-12));

// ── Basis functions: partition of unity and non-negativity, for every copy of the basis code ──────────
for (const [file, pages] of [
    ['app/shared/phase-1/iga-basis.js', '1.2, 1.3, 1.5'],
    ['app/simulations/iga-sim-1.4/src/engine/iga.js', '1.4'],
    ['app/simulations/iga-sim-1.8/src/engine/iga.js', '1.8'],
    ['app/shared/phase-1/iga-engine.js', '1.6, 1.7, NL'],
]) {
    test(`1-basis-partition-of-unity [${pages}]`, {
        pages, what: 'B-spline/NURBS basis sums to 1 and is non-negative (p = 1..4, uniform and non-uniform knots)',
        reference: 'Σ N_i(ξ) = 1, N_i ≥ 0', limit: 1e-12, unit: 'abs',
    }, async () => {
        const m = await importESM(file);
        let worst = 0, neg = 0;
        for (const p of [1, 2, 3, 4]) for (const ne of [1, 3, 7]) {
            const U = openUniform(p, ne);
            if (ne === 7) for (let i = p + 1; i < U.length - p - 1; i++) U[i] = U[i] ** 1.5;   // non-uniform
            const n = U.length - p - 1;
            for (const xi of samples()) {
                let N;
                if (m.BasisFunctions && m.BasisFunctions.evaluateAll) N = m.BasisFunctions.evaluateAll(n, p, xi, U);
                else { const e = new m.NURBSEngine(p, U, Array.from({ length: n }, (_, i) => ({ x: i, y: 0, w: 1 }))); N = e.evaluateAllBasis(xi); }
                let s = 0; for (const v of N) { s += v; if (v < -1e-14) neg++; }
                worst = Math.max(worst, Math.abs(s - 1));
            }
            // rational basis with non-unit weights also sums to 1
            if (m.NURBS && m.NURBS.evaluateAll) {
                const w = Array.from({ length: n }, (_, i) => 0.5 + (i % 3) * 0.4);
                for (const xi of samples(51)) { const R = m.NURBS.evaluateAll(n, p, xi, U, w); worst = Math.max(worst, Math.abs(R.reduce((a, b) => a + b, 0) - 1)); }
            }
        }
        if (neg) worst = Math.max(worst, 1);
        return { value: worst, detail: neg ? `${neg} negative basis values` : '' };
    });
}

test('1-basis-derivatives NURBSEngine', {
    pages: '1.6, 1.7, NL', what: '1st and 2nd basis derivatives (used for the beam stiffness) vs central finite differences',
    reference: 'finite differences of N_i(ξ)', limit: 1e-5, unit: 'rel',
}, async () => {
    const { NURBSEngine } = await importESM('app/shared/phase-1/iga-engine.js');
    let worst = 0;
    for (const p of [2, 3, 4]) {
        const U = openUniform(p, 5), n = U.length - p - 1;
        const e = new NURBSEngine(p, U, Array.from({ length: n }, (_, i) => ({ x: i / (n - 1), y: 0.5, w: 1 })));
        for (const xi of [0.07, 0.31, 0.5, 0.73, 0.93]) {
            const h = 1e-5;
            const N = (x) => e.evaluateAllBasis(x);
            const d1 = e.evaluateAllBasisDerivatives(xi, 1), d2 = e.evaluateAllBasisDerivatives(xi, 2);
            const Np = N(xi + h), Nm = N(xi - h), N0 = N(xi);
            const fd1 = Np.map((v, i) => (v - Nm[i]) / (2 * h)), fd2 = Np.map((v, i) => (v - 2 * N0[i] + Nm[i]) / (h * h));
            worst = Math.max(worst, maxRel(Array.from(d1), fd1), maxRel(Array.from(d2), fd2) > 1e-3 ? maxRel(Array.from(d2), fd2) : 0);
        }
    }
    return { value: worst };
});

// ── 1.8: exact circle and geometry-preserving refinement ───────────────────────────────────────────
test('1.8-circle-exact-and-refinement', {
    pages: '1.8', what: 'NURBS circle radius error, before and after h-, p- and k-refinement',
    reference: 'r = 1 exactly; refinement must not change the geometry', limit: 1e-9, unit: 'abs radius error',
}, async () => {
    const m = await importESM('app/simulations/iga-sim-1.8/src/engine/iga.js');
    const radiusErr = (c) => { let e = 0; for (const xi of samples(400)) { const q = m.Curve.evaluate(xi, c.degree, c.knots, c.points, c.weights); e = Math.max(e, Math.abs(Math.hypot(q.x, q.y) - 1)); } return e; };
    const c0 = m.createCircle(0, 0, 1);
    const errs = {
        base: radiusErr(c0),
        h: radiusErr(m.hRefine(c0.degree, c0.knots, c0.points, c0.weights)),
        p: radiusErr(m.pRefine(c0.degree, c0.knots, c0.points, c0.weights)),
        k: radiusErr(m.kRefine(c0.degree, c0.knots, c0.points, c0.weights, 1)),
    };
    return { value: Math.max(...Object.values(errs)), detail: Object.entries(errs).map(([k, v]) => `${k} ${v.toExponential(1)}`).join(', ') };
});

// ── 1.6: clamped–clamped beam, IGA and Hermite FEM vs Euler–Bernoulli ──────────────────────────────
function beamPage16(PhysicsEngine, NURBSEngine, degree, ne) {
    const U = openUniform(degree, ne), n = ne + degree;
    const nurbs = new NURBSEngine(degree, U, Array.from({ length: n }, (_, i) => ({ x: i / (n - 1), y: 0.5, w: 1 })));
    return { nurbs, physics: new PhysicsEngine(nurbs), n };
}
const clampedBCs = (n) => [{ index: 0, value: 0 }, { index: 1, value: 0 }, { index: n - 1, value: 0 }, { index: n - 2, value: 0 }];
const deflectionCurve = (nurbs, u) => samples(101).map(xi => { const N = nurbs.evaluateAllBasis(xi); let w = 0; for (let i = 0; i < u.length; i++) w += N[i] * u[i]; return w; });

for (const loadPos of [0.5, 0.3]) {
    test(`1.6-iga-beam-vs-analytic a=${loadPos}`, {
        pages: '1.6', what: `IGA clamped–clamped beam, P = 10 at ξ = ${loadPos}; p = 3 on 16 elements (page default 4 elements reported as detail)`,
        reference: 'Euler–Bernoulli closed form (Roark)', limit: 0.005, unit: 'max error / max deflection',
    }, async () => {
        const { PhysicsEngine } = await importESM('app/simulations/iga-sim-1.6/src/engine/physics.js');
        const { NURBSEngine } = await importESM('app/shared/phase-1/iga-engine.js');
        const err = (ne) => {
            const { nurbs, physics, n } = beamPage16(PhysicsEngine, NURBSEngine, 3, ne);
            const u = physics.solveStatics(physics.assembleIGALoad(loadPos, 10), clampedBCs(n));
            const exact = samples(101).map(x => ref.clampedClampedPointLoad(x, loadPos, 10, physics.EI));
            return maxRel(deflectionCurve(nurbs, u), exact);
        };
        const e4 = err(4), e16 = err(16);
        return { value: e16, detail: `page default (4 elements) ${(100 * e4).toFixed(2)}%: a point load between knots puts a kink a C² cubic cannot follow; converges with refinement` };
    });
}

test('1.6-hermite-fem-vs-analytic', {
    pages: '1.6', what: 'Hermite cubic FEM overlay (9 nodes, page default) at the nodes', reference: 'Euler–Bernoulli closed form',
    limit: 1e-6, unit: 'max error / max deflection',
}, async () => {
    const { PhysicsEngine } = await importESM('app/simulations/iga-sim-1.6/src/engine/physics.js');
    const { NURBSEngine } = await importESM('app/shared/phase-1/iga-engine.js');
    const { physics, n } = beamPage16(PhysicsEngine, NURBSEngine, 3, 4);
    const w = physics.solveFEM(0.5, 10, [{ index: 0 }, { index: n - 1 }], 9);
    const exact = Array.from(w, (_, i) => ref.clampedClampedPointLoad(i / 8, 0.5, 10, physics.EI));
    return { value: maxRel(Array.from(w), exact) };
});

// ── 1.7: bending and axial modes, ROM ───────────────────────────────────────────────────────────────
async function page17(degree = 3, ne = 4) {
    const { PhysicsEngine, ReferenceFEM } = await importESM('app/simulations/iga-sim-1.7/src/engine/physics.js');
    const { NURBSEngine } = await importESM('app/shared/phase-1/iga-engine.js');
    const U = openUniform(degree, ne), n = ne + degree;
    const cps = Array.from({ length: n }, (_, i) => { let x = 0; for (let j = 1; j <= degree; j++) x += U[i + j]; return { x: x / degree, y: 0.5, w: 1 }; });
    const nurbs = new NURBSEngine(degree, U, cps);
    const physics = new PhysicsEngine(nurbs);
    physics.E = 100;   // page default stiffness slider
    return { nurbs, physics, n, ReferenceFEM };
}

test('1.7-bending-vs-analytic', {
    pages: '1.7', what: 'IGA clamped–clamped beam, page defaults (p = 3, 4 elements, EI = 100, P = 10 at mid-span)',
    reference: 'Euler–Bernoulli closed form', limit: 0.02, unit: 'max error / max deflection',
}, async () => {
    const { nurbs, physics, n } = await page17();
    physics.physicsMode = 'bending';
    const u = physics.solveStatics(physics.assembleIGALoad(0.5, 10), clampedBCs(n));
    const w = deflectionCurve(nurbs, u);
    const exact = samples(101).map(x => ref.clampedClampedPointLoad(x, 0.5, 10, physics.E * physics.I));
    return { value: maxRel(w, exact), detail: `mid IGA ${w[50].toExponential(4)} vs exact ${exact[50].toExponential(4)}` };
});

test('1.7-axial-bar-vs-analytic', {
    pages: '1.7', what: 'Axial mode: bar fixed at x = 0, load P = 10 at the free end', reference: 'u(x) = P x / EA',
    limit: 0.01, unit: 'max error / tip displacement',
}, async () => {
    const { nurbs, physics, n } = await page17();
    physics.physicsMode = 'axial';
    const u = physics.solveStatics(physics.assembleIGALoad(1.0, 10), [{ index: 0, value: 0 }]);
    const w = deflectionCurve(nurbs, u);
    const exact = samples(101).map(x => 10 * x / (physics.E * physics.A));
    return { value: maxRel(w, exact), detail: `tip IGA ${w[100].toExponential(4)} vs exact ${exact[100].toExponential(4)}` };
});

test('1.7-rom-vs-full', {
    pages: '1.7', what: 'Modal ROM (3 sine modes, page default) vs full IGA solve, load at mid-span and at ξ = 0.3',
    reference: 'full IGA solution', limit: 0.05, unit: 'rel. L2 (worst case)',
}, async () => {
    const { nurbs, physics, n } = await page17();
    physics.physicsMode = 'bending';
    let worst = 0; const d = [];
    for (const a of [0.5, 0.3]) {
        const F = physics.assembleIGALoad(a, 10);
        const full = deflectionCurve(nurbs, physics.solveStatics(F, clampedBCs(n)));
        const rom = deflectionCurve(nurbs, physics.solveROM(F, clampedBCs(n), 3));
        const e = relL2(rom, full); worst = Math.max(worst, e); d.push(`a=${a}: ${(100 * e).toFixed(1)}%`);
    }
    return { value: worst, detail: d.join(', ') };
});

// ── Verification lab 2B.3 (iga-sim-nl): nonlinear clamped beam with stretching ────────────────────
async function pageNL() {
    const { PhysicsEngine } = await importESM('app/simulations/iga-sim-nl/src/engine/physics.js');
    const { NURBSEngine } = await importESM('app/shared/phase-1/iga-engine.js');
    const degree = 3, ne = 8, U = openUniform(degree, ne), n = ne + degree;
    const nurbs = new NURBSEngine(degree, U, Array.from({ length: n }, (_, i) => ({ x: i / (n - 1), y: 0.5, w: 1 })));
    const physics = new PhysicsEngine(nurbs);
    physics.E = 1000;   // page default
    return { nurbs, physics, n };
}

// Independent reference: finite differences for EI w'''' − N w'' = P δ(x − a), N = EA/(2L) ∫ w'² dx,
// clamped at both ends, iterated on N (fixed point). The page uses ξ ≡ x (L = 1).
function vonKarmanFD(EI, EA, P, a, n = 400) {
    const h = 1 / n, N = n + 1;
    let Nax = 0, w = new Float64Array(N);
    for (let it = 0; it < 200; it++) {
        const A = Array.from({ length: N }, () => new Float64Array(N)), b = new Float64Array(N);
        for (let i = 0; i < N; i++) {
            if (i < 2 || i > N - 3) { A[i][i] = 1; continue; }   // w0 = w1 = 0 (clamped), same at the far end
            const c4 = EI / h ** 4, c2 = Nax / (h * h);
            A[i][i - 2] += c4; A[i][i - 1] += -4 * c4 - c2; A[i][i] += 6 * c4 + 2 * c2; A[i][i + 1] += -4 * c4 - c2; A[i][i + 2] += c4;
        }
        b[Math.round(a / h)] = P / h;
        const wn = solveDense(A, b);
        let I = 0; for (let i = 0; i < N - 1; i++) I += ((wn[i + 1] - wn[i]) / h) ** 2 * h;
        const Nn = EA / 2 * I;
        const done = Math.abs(Nn - Nax) <= 1e-10 * Math.max(1, Math.abs(Nn));
        Nax = 0.5 * Nax + 0.5 * Nn; w = wn;
        if (done) break;
    }
    return { w, mid: w[Math.round(0.5 / h)], N: Nax };
}

test('NL-linear-limit-vs-analytic', {
    pages: 'NL (Verification Lab 2B.3)', what: 'Nonlinear solver at a tiny load (P = 0.01) must reduce to the linear beam',
    reference: 'Euler–Bernoulli closed form', limit: 0.02, unit: 'rel. error at mid-span',
}, async () => {
    const { nurbs, physics, n } = await pageNL();
    const r = physics.solveNonLinearStatics(physics.assembleIGALoad(0.5, 0.01), clampedBCs(n), 20, 'newton');
    const w = deflectionCurve(nurbs, r.u);
    const exact = ref.clampedClampedPointLoad(0.5, 0.5, 0.01, physics.flexuralRigidity);
    return { value: Math.abs(w[50] / exact - 1), detail: `IGA ${w[50].toExponential(4)} vs ${exact.toExponential(4)}` };
});

test('NL-stretching-vs-FD-reference', {
    pages: 'NL (Verification Lab 2B.3)', what: 'Nonlinear clamped–clamped beam with axial stretching at the page default load (P = 100)',
    reference: 'independent finite-difference solution of EI w′′′′ − N w″ = P δ, N = EA/2L ∫w′²', limit: 0.03, unit: 'rel. error at mid-span',
}, async () => {
    const { nurbs, physics, n } = await pageNL();
    const r = physics.solveNonLinearStatics(physics.assembleIGALoad(0.5, 100), clampedBCs(n), 20, 'newton');
    const w = deflectionCurve(nurbs, r.u);
    const fd = vonKarmanFD(physics.flexuralRigidity, physics.axialRigidity, 100, 0.5);
    const lin = ref.clampedClampedPointLoad(0.5, 0.5, 100, physics.flexuralRigidity);
    return { value: Math.abs(w[50] / fd.mid - 1), detail: `IGA ${w[50].toFixed(4)}, FD ${fd.mid.toFixed(4)}, linear would be ${lin.toFixed(4)}; Newton iterations ${r.iterations}` };
});

test('NL-newton-residual-shown', {
    pages: 'NL (Verification Lab 2B.3)', what: 'Final Newton residual that the page plots, relative to the load (P = 100)',
    reference: 'a converged Newton solve should drive it below 1e-8 of the load', limit: 1e-8, unit: 'residual / |F|',
}, async () => {
    const { physics, n } = await pageNL();
    const F = physics.assembleIGALoad(0.5, 100);
    const r = physics.solveNonLinearStatics(F, clampedBCs(n), 20, 'newton');
    const last = r.residualHistory[r.residualHistory.length - 1], f = Math.hypot(...F);
    return { value: last / f, detail: `${r.iterations} iterations (max 20); residual history ${r.residualHistory.slice(0, 4).map(x => x.toExponential(1)).join(' → ')} … ${last.toExponential(1)}` };
});

test('NL-rom-vs-full', {
    pages: 'NL (Verification Lab 2B.3)', what: 'Nonlinear 3-mode ROM (page default basis "igen") vs full nonlinear IGA, P = 100',
    reference: 'full nonlinear IGA', limit: 0.05, unit: 'rel. L2',
}, async () => {
    const { nurbs, physics, n } = await pageNL();
    const bcs = clampedBCs(n), F = physics.assembleIGALoad(0.5, 100);
    const full = deflectionCurve(nurbs, physics.solveNonLinearStatics(F, bcs, 20, 'newton').u);
    const phi = physics.getModalBasis(3, bcs, 'igen');
    const rom = deflectionCurve(nurbs, physics.solveNonLinearROM(F, bcs, 3, 20, 'newton', null, phi).u);
    return { value: relL2(rom, full) };
});

test('NL-pure-bending-circle', {
    pages: 'NL (Verification Lab 2B.3)', what: 'Torque mode: a moment M = 2π EI / L must roll the beam into a full circle',
    reference: 'κ = M / EI; tip returns to the root', limit: 1e-3, unit: 'tip-to-root distance / L',
}, async () => {
    const { physics } = await pageNL();
    const pts = physics.solveTorqueToCircle(2 * Math.PI * physics.flexuralRigidity);
    const a = pts[0], b = pts[pts.length - 1];
    return { value: Math.hypot(b.x - a.x, b.y - a.y) };
});

report();
