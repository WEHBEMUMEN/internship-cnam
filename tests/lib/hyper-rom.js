/**
 * Shared test for the Phase 3 hyper-reduction pages (DEIM / UDEIM / ECSW): train with the page's own
 * trainAll() at its default settings, then compare the page's own Galerkin and hyper-reduced solves with
 * the page's full-order solve at loads that are not training loads.
 */
const { test, relL2, missingScripts } = require('./harness');
const { loadPage, makeApp } = require('./page-app');

function registerHyperRomTests(page, { className, hyperMethod, label = hyperMethod, testLoads = [200, 525], dom = {}, limit = 0.02 }) {
    let pending = null;
    const ready = () => pending || (pending = train());   // train once, even if it fails
    const train = async () => {
        loadPage(page, { dom });
        const app = makeApp(className);
        await app.trainAll();
        app.solverFOM.E = 100000; app.solverFOM.nu = 0.3;
        const rows = testLoads.map(f => {
            const fom = app.solve('fom', f).result;
            const gal = app.solve('galerkin', f).result;
            const hyp = app.solve(hyperMethod, f);
            const hist = hyp.result.residualHistory || [];
            const last = hist.length ? (hist[hist.length - 1].norm ?? hist[hist.length - 1]) : NaN;
            return { f, gal: relL2(gal.u, fom.u), hyp: relL2(hyp.result.u, fom.u), sampled: hyp.meta.sampled || '', iters: hist.length, last };
        });
        return { app, rows };
    };
    const fmt = (rows, key) => rows.map(r => `F=${r.f}: ${(100 * r[key]).toFixed(2)}%`).join(', ');
    test(`${page}-galerkin-vs-fom`, {
        pages: page, what: `POD-Galerkin after the page's own training at its defaults, tip loads ${testLoads.join(', ')} (unseen)`,
        reference: "page's full nonlinear solve", limit, unit: 'rel. L2 (worst case)',
    }, async () => { const { app, rows } = await ready(); return { value: Math.max(...rows.map(r => r.gal)), detail: `${fmt(rows, 'gal')}; k = ${app.k}` }; });
    test(`${page}-${label}-vs-fom`, {
        pages: page, what: `${label.toUpperCase()} hyper-reduced ROM after the page's own training, same unseen loads`,
        reference: "page's full nonlinear solve", limit, unit: 'rel. L2 (worst case)',
    }, async () => {
        const { app, rows } = await ready();
        const r = rows[0];
        const miss = missingScripts.length ? `; index.html loads missing file(s): ${missingScripts.join(', ')}` : '';
        return { value: Math.max(...rows.map(x => x.hyp)), detail: `${fmt(rows, 'hyp')}; ${r.sampled}; Newton ${r.iters} its, last residual ${Number(r.last).toExponential(1)}${miss}` };
    });
}

module.exports = { registerHyperRomTests };
