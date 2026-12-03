/**
 * Shared helpers for the phase error tests.
 *
 * Every test runs a page's own physics code headless in Node and compares it with a trusted reference
 * (analytic solution, a finer mesh, or the full-order model), then reports one error number against a limit.
 *
 *  - loadClassic(files): runs classic <script> files in order, like the browser does (top-level classes become
 *    shared globals). Each test file runs in its own process (see run-all.js) because several pages declare
 *    classes with the same name.
 *  - importESM(file): imports a Phase 1 ES module.
 *  - test(...): registers a test; report() runs them and prints one JSON line per result for run-all.js.
 */
const fs = require('fs');
const path = require('path');
const vm = require('vm');
const { pathToFileURL } = require('url');

const ROOT = path.resolve(__dirname, '..', '..');
const abs = (rel) => path.join(ROOT, rel);

// ── Silence page logging while physics runs ────────────────────────────────
const realConsole = { log: console.log, warn: console.warn, error: console.error, info: console.info, debug: console.debug,
    group: console.group, groupCollapsed: console.groupCollapsed, groupEnd: console.groupEnd, table: console.table, time: console.time, timeEnd: console.timeEnd, trace: console.trace };
function mute() { for (const k of Object.keys(realConsole)) console[k] = () => {}; }
function unmute() { Object.assign(console, realConsole); }
function quietly(fn) { mute(); try { return fn(); } finally { unmute(); } }
async function quietlyAsync(fn) { mute(); try { return await fn(); } finally { unmute(); } }

// ── Loading page code ──────────────────────────────────────────────────────
function installBrowserShims() {
    if (globalThis.window) return;
    globalThis.window = globalThis;
    globalThis.self = globalThis;
    globalThis.performance = globalThis.performance || require('perf_hooks').performance;
    globalThis.addEventListener = () => {};
    globalThis.removeEventListener = () => {};
    globalThis.requestAnimationFrame = () => 0;
    globalThis.localStorage = { getItem: () => null, setItem() {}, removeItem() {} };
    const el = () => ({ style: {}, classList: { add() {}, remove() {}, toggle() {}, contains: () => false }, addEventListener() {},
        appendChild() {}, setAttribute() {}, getContext: () => null, querySelector: () => null, querySelectorAll: () => [],
        textContent: '', innerHTML: '', value: '', dataset: {} });
    globalThis.document = { getElementById: () => null, querySelector: () => null, querySelectorAll: () => [],
        createElement: el, addEventListener() {}, body: el(), readyState: 'complete' };
}

const missingScripts = [];
function loadClassic(files, { skipMissing = false } = {}) {
    installBrowserShims();
    quietly(() => {
        for (const rel of files) {
            if (skipMissing && !fs.existsSync(abs(rel))) { missingScripts.push(rel); continue; }   // a 404 <script> is ignored by browsers
            const code = fs.readFileSync(abs(rel), 'utf8');
            vm.runInThisContext(code, { filename: abs(rel) });
        }
    });
}

async function importESM(rel) {
    return quietlyAsync(() => import(pathToFileURL(abs(rel)).href));
}

// ml-matrix is loaded from a CDN in the pages (6.11.1); tests use the same version from tests/node_modules.
function installMlMatrix() {
    if (globalThis.mlMatrix) return;
    try { globalThis.mlMatrix = require(path.join(__dirname, '..', 'node_modules', 'ml-matrix')); }
    catch (e) { throw new Error('ml-matrix missing: run "npm install" in the tests folder'); }
    globalThis.window.mlMatrix = globalThis.mlMatrix;
}
// math.js is loaded from a CDN in the 5.1x / 5.2 pages (11.8.0); same version from tests/node_modules.
function installMathJs() {
    installBrowserShims();
    if (globalThis.math) return;
    try { globalThis.math = require(path.join(__dirname, '..', 'node_modules', 'mathjs')); }
    catch (e) { throw new Error('mathjs missing: run "npm install" in the tests folder'); }
}

// DOM stub for running page app classes headless: every element exists, accepts any property, and returns
// the value configured with setDom({ id: value }) (inputs, selects, checkboxes).
const domValues = {};
function setDom(values) { Object.assign(domValues, values); }
function stubElement(id) {
    const store = { id, style: {}, dataset: {}, textContent: '', innerHTML: '', innerText: '', disabled: false, checked: false,
        value: id in domValues ? domValues[id] : '', max: '', min: '', width: 300, height: 150, children: [] };
    if (typeof domValues[id] === 'boolean') store.checked = domValues[id];
    const noop = () => {};
    const classList = { add: noop, remove: noop, toggle: noop, replace: noop, contains: () => false };
    return new Proxy(store, {
        get(o, k) {
            if (k in o) return o[k];
            if (k === 'classList') return classList;
            if (k === 'getContext') return () => new Proxy({}, { get: () => noop });
            if (k === 'getBoundingClientRect') return () => ({ left: 0, top: 0, width: 300, height: 150 });
            if (k === 'querySelector') return () => stubElement('');
            if (k === 'querySelectorAll') return () => [];
            return noop;
        },
        set(o, k, v) { o[k] = v; return true; },
    });
}
function installDomStub() {
    installBrowserShims();
    const els = {};
    globalThis.document.getElementById = (id) => els[id] || (els[id] = stubElement(id));
    globalThis.document.querySelector = (sel) => stubElement(sel);
    globalThis.document.createElement = (tag) => stubElement(tag);
    globalThis.alert = () => {};
}

// Deterministic Math.random (pages shuffle train/test splits)
function seedRandom(seed = 12345) {
    let s = seed >>> 0;
    Math.random = () => { s = (s * 1664525 + 1013904223) >>> 0; return s / 4294967296; };
}

// ── Numbers ────────────────────────────────────────────────────────────────
function norm(a) { let s = 0; for (const x of a) s += x * x; return Math.sqrt(s); }
function relL2(a, ref) { let n = 0, d = 0; for (let i = 0; i < ref.length; i++) { n += (a[i] - ref[i]) ** 2; d += ref[i] ** 2; } return Math.sqrt(n / (d || 1e-300)); }
function maxRel(a, ref) { let m = 0, s = 0; for (let i = 0; i < ref.length; i++) { m = Math.max(m, Math.abs(a[i] - ref[i])); s = Math.max(s, Math.abs(ref[i])); } return m / (s || 1e-300); }
const pct = (x) => 100 * x;

// Dense linear solve (partial pivoting), independent of the page solvers.
function solveDense(A, b) {
    const n = b.length, M = A.map(r => Float64Array.from(r)), x = Float64Array.from(b);
    for (let i = 0; i < n; i++) {
        let p = i; for (let r = i + 1; r < n; r++) if (Math.abs(M[r][i]) > Math.abs(M[p][i])) p = r;
        [M[i], M[p]] = [M[p], M[i]]; [x[i], x[p]] = [x[p], x[i]];
        for (let r = i + 1; r < n; r++) { const f = M[r][i] / M[i][i]; if (!f) continue; for (let c = i; c < n; c++) M[r][c] -= f * M[i][c]; x[r] -= f * x[i]; }
    }
    for (let i = n - 1; i >= 0; i--) { let s = x[i]; for (let c = i + 1; c < n; c++) s -= M[i][c] * x[c]; x[i] = s / M[i][i]; }
    return x;
}

// ── Registering and reporting ──────────────────────────────────────────────
const tests = [];
/**
 * test(id, { pages, what, reference, limit, unit }, fn)
 *   fn returns { value, detail? } where value is the error (same unit as limit). Pass = value <= limit.
 *   Throwing marks the test as an error (crash), which counts as a failure.
 */
function test(id, meta, fn) { tests.push({ id, meta, fn }); }

async function report() {
    const only = process.env.TEST_ONLY;
    for (const t of tests) {
        if (only && !t.id.includes(only)) continue;
        const t0 = Date.now();
        let out;
        try {
            const r = await quietlyAsync(() => Promise.resolve(t.fn()));
            const pass = Number.isFinite(r.value) && r.value <= t.meta.limit;
            out = { id: t.id, ...t.meta, value: r.value, detail: r.detail || '', status: pass ? 'PASS' : 'FAIL' };
        } catch (e) {
            out = { id: t.id, ...t.meta, value: null, detail: String(e && e.stack || e).split('\n').slice(0, 3).join(' | '), status: 'ERROR' };
        }
        out.ms = Date.now() - t0;
        process.stdout.write('RESULT ' + JSON.stringify(out) + '\n');
    }
}

module.exports = { missingScripts, ROOT, abs, loadClassic, importESM, installMlMatrix, installMathJs, installDomStub, setDom, seedRandom, quietly, quietlyAsync, mute, unmute,
    norm, relL2, maxRel, pct, solveDense, test, report };
