/**
 * Runs a page's own app class headless: loads every local classic script of the page in index.html order
 * (UI files included), stubs Three.js / Chart.js / the DOM, reads the page's default input values from
 * index.html, constructs the app with its real constructor, and exposes its training and solve methods.
 */
const fs = require('fs');
const vm = require('vm');
const path = require('path');
const { abs, loadClassic, installMlMatrix, installMathJs, installDomStub, setDom, seedRandom, quietly } = require('./harness');

// A value that is every object, function and constructor at once: absorbs any rendering call.
const ANY = new Proxy(function () {}, {
    get: (t, k) => (k === Symbol.toPrimitive ? () => 0 : k === 'then' ? undefined : k === Symbol.iterator ? function* () {} : ANY),
    apply: () => ANY, construct: () => ANY, set: () => true,
});

// Defaults from the page's HTML: <input id value>, <input type=checkbox checked>, <select> first/selected option.
function pageDefaults(page) {
    const html = fs.readFileSync(abs(`app/simulations/iga-sim-${page}/index.html`), 'utf8').replace(/<!--[\s\S]*?-->/g, '');   // ignore commented-out tags
    const out = {};
    for (const m of html.matchAll(/<input\b[^>]*>/g)) {
        const tag = m[0], id = (tag.match(/\bid="([^"]+)"/) || [])[1];
        if (!id) continue;
        if (/type="checkbox"/.test(tag)) out[id] = /\bchecked\b/.test(tag);
        else { const v = (tag.match(/\bvalue="([^"]*)"/) || [])[1]; if (v !== undefined) out[id] = v; }
    }
    for (const m of html.matchAll(/<select\b[^>]*\bid="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g)) {
        const opts = [...m[2].matchAll(/<option\b[^>]*value="([^"]*)"([^>]*)>/g)];
        const sel = opts.find(o => /\bselected\b/.test(o[2])) || opts[0];
        if (sel) out[m[1]] = sel[1];
    }
    return out;
}

function localScripts(page) {
    const html = fs.readFileSync(abs(`app/simulations/iga-sim-${page}/index.html`), 'utf8').replace(/<!--[\s\S]*?-->/g, '');   // ignore commented-out tags
    const dir = `app/simulations/iga-sim-${page}`;
    return [...html.matchAll(/<script\b([^>]*)\bsrc="([^"]+)"([^>]*)><\/script>/g)]
        .filter(m => !/^https?:/.test(m[2]))
        .map(m => ({ file: path.posix.normalize(`${dir}/${m[2].split('?')[0]}`), module: /type="module"/.test(m[1] + m[3]) }))
        // a type="module" script without import/export behaves like a classic one (apart from scope), so it can run the same way
        .filter(s => !s.module || (fs.existsSync(abs(s.file)) && !/^\s*(import|export)\b/m.test(fs.readFileSync(abs(s.file), 'utf8'))))
        .map(s => s.file)
        .filter(f => !/performance\.js$/.test(f));
}

function loadPage(page, { dom = {}, seed = 7 } = {}) {
    installDomStub();
    installMlMatrix();
    if (/mathjs@/.test(fs.readFileSync(abs(`app/simulations/iga-sim-${page}/index.html`), 'utf8'))) installMathJs();   // only where the page loads it
    seedRandom(seed);
    globalThis.THREE = ANY; globalThis.Chart = ANY; globalThis.katex = ANY; globalThis.renderMathInElement = () => {};
    globalThis.innerWidth = 1200; globalThis.innerHeight = 800; globalThis.devicePixelRatio = 1;
    setDom({ ...pageDefaults(page), ...dom });
    loadClassic(localScripts(page), { skipMissing: true });
}

// Construct the page's app class with its real constructor; rendering/UI refreshes become no-ops.
function makeApp(className, overrides = {}) {
    const Cls = vm.runInThisContext(className);
    const app = quietly(() => new Cls());
    const noop = () => {};
    for (const m of ['updatePhysics', 'runOnlineAudit', '_updateStats', 'updateMesh', '_render', 'renderDOFs',
        'updateSpeedupChart', 'updateCharts', 'updateFDChart', 'animate'])
        if (typeof app[m] === 'function') app[m] = noop;
    if (app.solverFOM) app.solverFOM._debugMath = false;
    globalThis.app = app;   // pages set window.app on load and some engines read it
    Object.assign(app, overrides);
    return app;
}

module.exports = { ANY, pageDefaults, localScripts, loadPage, makeApp };
