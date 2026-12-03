#!/usr/bin/env node
/**
 * Runs every phase error test and prints one table.
 *
 *   node tests/run-all.js                 all phases
 *   node tests/run-all.js 3 4             only phase-3 and phase-4 test files
 *   TEST_ONLY=1.7 node tests/run-all.js   only tests whose id contains "1.7"
 *   node tests/run-all.js --md out.md     also write the table as markdown
 *
 * Exit code 1 if any test fails or crashes.
 */
const { spawnSync } = require('child_process');
const fs = require('fs');
const path = require('path');

const argv = process.argv.slice(2);
const mdIdx = argv.indexOf('--md');
const mdFile = mdIdx >= 0 ? argv[mdIdx + 1] : null;
const filters = argv.filter((a, i) => !a.startsWith('--') && (mdIdx < 0 || i !== mdIdx + 1));

const files = fs.readdirSync(__dirname).filter(f => /^phase-.*\.test\.js$/.test(f))
    .filter(f => !filters.length || filters.some(p => f.startsWith(`phase-${p}`))).sort();

const results = [];
for (const f of files) {
    const t0 = Date.now();
    const r = spawnSync(process.execPath, [path.join(__dirname, f)], { encoding: 'utf8', maxBuffer: 64 << 20, env: process.env, timeout: 30 * 60 * 1000 });
    const lines = (r.stdout || '').split('\n').filter(l => l.startsWith('RESULT '));
    lines.forEach(l => results.push({ file: f, ...JSON.parse(l.slice(7)) }));
    if (r.status !== 0 && !lines.length) results.push({ file: f, id: f, status: 'ERROR', pages: '', what: 'test file crashed', value: null, limit: 0, unit: '', detail: ((r.stderr || '') + (r.error ? r.error.message : '')).split('\n').slice(0, 4).join(' | ') });
    process.stderr.write(`${f}: ${lines.length} tests in ${((Date.now() - t0) / 1000).toFixed(1)} s\n`);
}

const fmt = (v, unit) => v == null ? '—' : (Math.abs(v) < 1e-3 && v !== 0 ? v.toExponential(1) : (unit && /rel|error \/|L2|%/.test(unit) ? (100 * v).toFixed(2) + '%' : v.toPrecision(3)));
const fmtLimit = (v, unit) => (Math.abs(v) < 1e-3 ? v.toExponential(0) : (unit && /rel|error \/|L2|%/.test(unit) ? (100 * v).toFixed(1) + '%' : String(v)));
const icon = { PASS: 'PASS', FAIL: 'FAIL', ERROR: 'ERR ' };
for (const r of results) {
    console.log(`${icon[r.status]}  ${r.id.padEnd(46)} ${fmt(r.value, r.unit).padStart(9)} (limit ${fmtLimit(r.limit, r.unit)})  [${r.pages}]${r.detail ? '  ' + r.detail : ''}`);
}
const n = (s) => results.filter(r => r.status === s).length;
console.log(`\n${n('PASS')} passed, ${n('FAIL')} failed, ${n('ERROR')} crashed (${results.length} tests)`);

if (mdFile) {
    const md = ['| Status | Test | Pages | What is checked | Reference | Error | Limit | Detail |', '|---|---|---|---|---|---|---|---|',
        ...results.map(r => `| ${r.status} | ${r.id} | ${r.pages} | ${r.what} | ${r.reference || ''} | ${fmt(r.value, r.unit)} | ${fmtLimit(r.limit, r.unit)} (${r.unit}) | ${String(r.detail).replace(/\|/g, '/')} |`)];
    fs.writeFileSync(mdFile, md.join('\n') + '\n');
}
process.exit(n('FAIL') + n('ERROR') ? 1 : 0);
