/**
 * Shared tests for the Phase 5.3 / 5.3a / 5.3b plate-with-notch pages (MappingSolver: one reference patch, the shape
 * parameters μ (notch position) and r (notch depth) pulled back through a geometric map).
 *   - mapped FOM vs naive FOM (the naive model meshes the notched geometry directly): checks the pullback
 *   - Galerkin / ECSW reduced models vs the mapped FOM at settings they were not trained on (5.3a, 5.3b)
 * Template: .claude/skills/iga-rom-validation/scripts/rom-vs-fom-53b.js
 */
const { loadClassic, test } = require('./harness');

const STEPS = 120;   // dt = 0.05 → 6 s
function errors(a, ref) {
    let n = 0, d = 0, m = 0, peak = 0;
    for (let i = 0; i < ref.length; i++) { n += (a[i] - ref[i]) ** 2; d += ref[i] ** 2; m = Math.max(m, Math.abs(a[i] - ref[i])); peak = Math.max(peak, Math.abs(ref[i])); }
    return { relL2: Math.sqrt(n / (d || 1e-300)), maxOfPeak: m / (peak || 1e-300) };
}

function registerMappingTests(page, { rom = false, geometryRetrains = false }) {
    loadClassic(['app/shared/iga/nurbs-2d.js', 'app/shared/iga/iga-solver-2d.js', 'app/shared/phase-5/plate-hole/geometry-factory.js',
        `app/simulations/iga-sim-${page}/src/core/solver.js`]);
    const make = (type, c) => {
        const s = new MappingSolver(new NURBS2D());
        s.initializeReference(0, 0);
        if (geometryRetrains) { s.mu = c.mu; s.r = c.r; }     // setter retrains the ROM for this geometry, like the sliders
        s.forceAmp = c.amp; s.forceFreq = c.freq;
        if (rom) { s.mappedSolverType = type; s.useECSW = type === 'ECSW'; }
        return s;
    };
    const tipDof = (s) => { const nU = s.referencePatch.controlPoints.length, nV = s.referencePatch.controlPoints[0].length; return ((nU - 1) * nV + 1) * 2 + 1; };
    const traces = (s, c, naive) => {
        const tip = tipDof(s), m = [], n = [];
        for (let k = 0; k < STEPS; k++) { s.stepDynamics(c.mu, c.r, naive, true); m.push(s.uMapped[tip]); if (naive) n.push(s.uNaive[tip]); }
        return { mapped: m, naive: n };
    };
    const fmt = (e) => `${(100 * e.relL2).toFixed(2)}% L2, ${(100 * e.maxOfPeak).toFixed(2)}% max`;

    const DEFAULT = { name: 'default', mu: 5.0, r: 0.3, amp: 150, freq: 1.2 };
    const DEEP = { name: 'deep notch', mu: 3.5, r: 0.6, amp: 200, freq: 1.8 };

    test(`${page}-mapped-vs-naive-fom (default geometry)`, {
        pages: page, what: `Page default geometry μ = 5, r = 0.3, load 150 sin(2π·1.2 t): mapped full model vs naive full model, tip y over ${STEPS} steps`,
        reference: 'naive full model (meshes the notched shape directly)', limit: 0.02, unit: 'max error / peak',
    }, () => { const t = traces(make('FOM', DEFAULT), DEFAULT, true), e = errors(t.mapped, t.naive); return { value: e.maxOfPeak, detail: fmt(e) }; });

    test(`${page}-mapped-vs-naive-fom (deep notch)`, {
        pages: page, what: `Deep notch μ = 3.5, r = 0.6, load 200 sin(2π·1.8 t): same comparison`,
        reference: 'naive full model', limit: 0.02, unit: 'max error / peak',
    }, () => { const t = traces(make('FOM', DEEP), DEEP, true), e = errors(t.mapped, t.naive); return { value: e.maxOfPeak, detail: `${fmt(e)} (the coarse quasi-interpolated notch of the naive model differs from the mapped shape; shrinks with refinement)` }; });

    if (!rom) return;
    const cases = [
        { name: 'strong+fast', mu: 5.0, r: 0.3, amp: 300, freq: 2.5 },
        { name: 'weak+slow', mu: 5.0, r: 0.3, amp: 50, freq: 0.5 },
        DEEP,
    ];
    for (const type of ['Galerkin', 'ECSW']) {
        test(`${page}-${type.toLowerCase()}-vs-mapped-fom`, {
            pages: page, what: `${type} ROM after the page's own training, ${cases.map(c => `${c.name} (μ ${c.mu}, r ${c.r}, ${c.amp} N, ${c.freq} Hz)`).join('; ')}: tip y over ${STEPS} steps`,
            reference: 'mapped full model, same settings', limit: 0.02, unit: 'max error / peak (worst case)',
        }, () => {
            const rows = cases.map(c => {
                const fom = traces(make('FOM', c), c, false).mapped, s = make(type, c), red = traces(s, c, false).mapped;
                return { c, e: errors(red, fom), s };
            });
            const s = rows[0].s, info = type === 'ECSW' ? `; ${s.ecswElements.length}/${s.precomputedGauss.length} elements` : '';
            return { value: Math.max(...rows.map(r => r.e.maxOfPeak)), detail: rows.map(r => `${r.c.name}: ${fmt(r.e)}`).join('; ') + `; ${s.Phi ? s.Phi.length : '?'} modes${info}` };
        });
    }
}

module.exports = { registerMappingTests };
