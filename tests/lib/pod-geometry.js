/**
 * Shared tests for the Phase 5.1a / 5.1b / 5.2 shape-parametric linear POD pages (AppState + SolverBridge):
 *   - full model vs Kirsch on a shape that is not the default (5.1x: quarter plate with a hole)
 *   - the page's own training sweep, then its POD-Galerkin (and ECSW) solves vs its full solve on an unseen shape
 */
const { test, relL2, solveDense } = require('./harness');
const { loadPage } = require('./page-app');
const ref = require('./references');

function registerPodGeometryTests(page, { geometry, unseen, ecsw = false, kirschShape = null, endLoadCheck = false }) {
    let pending = null;
    const app = () => {
        if (!pending) pending = (async () => {
            loadPage(page);
            const a = globalThis.app;                   // app-state.js creates window.app
            await a.updateGeometry();                   // the page's first frame (sets activePatch, used by ECSW training)
            return a;
        })();
        return pending;
    };
    let trainedP = null;
    const trained = () => trainedP || (trainedP = (async () => { const a = await app(); await a.runSweep(); return a; })());
    const patchFor = (a, prm) => a.factory.refine(geometry(a, prm), a.params.h, a.params.p);
    const label = Object.entries(unseen).map(([k, v]) => `${k} = ${v}`).join(', ');

    if (kirschShape) test(`${page}-fom-vs-kirsch (shape ${Object.values(kirschShape).join('/')})`, {
        pages: page, what: `Full model on a non-default shape (R, L1, L2 = ${Object.values(kirschShape).join(', ')}) at the page mesh: σxx at the top of the hole`,
        reference: 'Kirsch (the page applies the exact Kirsch traction on the outer edges, so the solution is Kirsch for every shape): σxx = 3σ', limit: 0.05, unit: 'rel',
    }, async () => {
        const a = await app(), s = a.solver;
        const scf = (h) => {
        const patch = a.factory.refine(geometry(a, kirschShape), h, a.params.p), u = a.bridge.solveLinearStatic(patch, a.params.Tx).u;
        let best = null;
        for (let i = 0; i <= 200; i++) for (const v of [0, 1e-6]) {   // hole edge is v = 0; find the point closest to (0, R)
            const uu = i / 200, q = s.engine.getSurfaceState(patch, uu, v).position, d = Math.hypot(q.x, q.y - kirschShape.R);
            if (!best || d < best.d) best = { d, uu, v };
        }
        return { sx: s.getNumericalStress(patch, u, best.uu, Math.max(best.v, 1e-6), s.E, s.nu).sxx, keepsR: patch.params && patch.params.R === kirschShape.R };
        };
        const exact = ref.kirsch(kirschShape.R, Math.PI / 2, kirschShape.R, a.params.Tx).sxx, page = scf(a.params.h), fine = scf(a.params.h + 1);
        return { value: Math.abs(page.sx / exact - 1), detail: `σxx ${page.sx.toFixed(2)} vs ${exact.toFixed(2)} at the page mesh (h = ${a.params.h}); ${fine.sx.toFixed(2)} at h = ${a.params.h + 1} (${(100 * Math.abs(fine.sx / exact - 1)).toFixed(2)}%); refined patch ${page.keepsR ? 'keeps' : 'LOSES'} params.R` };
    });

    if (endLoadCheck) test(`${page}-load-on-free-end`, {
        pages: page, what: 'Page default beam: share of the applied nodal load that acts on the free end x = L',
        reference: 'a cantilever end load: 100%', limit: 0.01, unit: '1 − share',
    }, async () => {
        const a = await app(), patch = a.activePatch, F = a.solver.calculateNodalTraction(patch, a.params.Tx, 'right');
        const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length; let all = 0, end = 0, fx = 0, fy = 0;
        for (let k = 0; k < F.length; k += 2) { const n = k / 2, m = Math.hypot(F[k], F[k + 1]); all += m; fx += F[k]; fy += F[k + 1]; if (Math.floor(n / nV) === nU - 1) end += m; }
        return { value: 1 - end / all, detail: `resultant (${fx.toFixed(1)}, ${fy.toFixed(1)}) = Tx · H on the end face` };
    });

    test(`${page}-pod-galerkin-vs-fom (unseen shape)`, {
        pages: page, what: `Page's own training sweep and POD basis, then its reduced solve on an unseen shape (${label})`,
        reference: "page's full linear solve, same shape", limit: 0.01, unit: 'rel. L2 of displacements',
    }, async () => {
        const a = await trained(), patch = patchFor(a, unseen);
        const fom = a.bridge.solveLinearStatic(patch, a.params.Tx).u, rom = a.bridge.solveReduced(patch, a.basis, a.params.Tx).u;
        // best possible answer in the same basis (orthogonal projection) shows whether the basis or the solve is at fault
        const B = a.basis, k = B[0].length, G = Array.from({ length: k }, (_, i) => Array.from({ length: k }, (_, j) => B.reduce((s, r) => s + r[i] * r[j], 0)));
        const c = solveDense(G, Array.from({ length: k }, (_, i) => B.reduce((s, r, d) => s + r[i] * fom[d], 0)));
        const proj = B.map(r => r.reduce((s, x, i) => s + x * c[i], 0));
        return { value: relL2(rom, fom), detail: `k = ${k}, ${a.collector.count} snapshots; projection of the full answer onto the basis: ${(100 * relL2(proj, fom)).toFixed(3)}%` };
    });

    if (ecsw) test(`${page}-ecsw-vs-fom (unseen shape)`, {
        pages: page, what: `Page's ECSW hyper-reduced solve, same unseen shape (${label})`,
        reference: "page's full linear solve, same shape", limit: 0.02, unit: 'rel. L2 of displacements',
    }, async () => {
        const a = await trained(), patch = patchFor(a, unseen);
        const fom = a.bridge.solveLinearStatic(patch, a.params.Tx).u, red = a.bridge.solveECSW(patch, a.basis, a.ecswData, a.params.Tx).u;
        const nEl = (a.activePatch.elements || []).length;
        return { value: relL2(red, fom), detail: `${a.ecswData.indices.length}${nEl ? ' / ' + nEl : ''} elements (weights trained on the default shape only)` };
    });
}

module.exports = { registerPodGeometryTests };
