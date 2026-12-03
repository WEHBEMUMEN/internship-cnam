#!/usr/bin/env node
/**
 * Load a simulation page's classic <script> files into Node, in page order, the way a browser would:
 * one shared global scope, window === globalThis. Lets you call the page's solver classes directly.
 *
 * CLI (lists what a page loads, so you can choose which files to run):
 *   node load-page-scripts.js <repoRoot> app/simulations/iga-sim-5.3b/index.html
 *
 * Module:
 *   const { loadScripts, pageScripts } = require('./load-page-scripts.js');
 *   loadScripts(root, ['app/shared/iga/nurbs-2d.js', ...], { quiet: true });
 *
 * Only load physics/solver files. UI files (ui-manager, visuals, dom-manager, charts) touch the DOM
 * and will throw in Node. ES-module pages (type="module") must be imported instead; see SKILL.md.
 */
const vm = require('vm');
const fs = require('fs');
const path = require('path');

/** Local <script src> entries of a page, in order, with query strings removed. */
function pageScripts(root, pagePath) {
  const html = fs.readFileSync(path.join(root, pagePath), 'utf8');
  const dir = path.posix.dirname(pagePath.replace(/\\/g, '/'));
  const out = [];
  const re = /<script\b([^>]*)\bsrc\s*=\s*["']([^"']+)["']([^>]*)>/gi;
  let m;
  while ((m = re.exec(html))) {
    const attrs = m[1] + ' ' + m[3];
    const src = m[2];
    if (/^(https?:)?\/\//i.test(src)) continue;                // CDN
    const file = path.posix.normalize(path.posix.join(dir, src.split(/[?#]/)[0]));
    const isModule = /type\s*=\s*["']module["']/i.test(attrs);
    const looksUi = /(^|\/)(ui|charts?)\//.test(file) || /(ui-manager|visuals|dom-manager|app-charts|app-ui|app-visuals|performance)\b/.test(file);
    const isEntry = /\/(main|app-core|app-state)(-\d+)?\.js$/.test(file); // page wiring: usually reads the DOM on load
    out.push({ file, isModule, looksUi, isEntry });
  }
  return out;
}

/**
 * Run classic scripts in the current global context. Top-level class/const declarations become shared
 * globals, exactly as with browser <script> tags.
 * options.quiet: silence console.log while loading AND afterwards (engines log a lot); restore with the
 *                returned restore() before printing your own results.
 */
function loadScripts(root, files, options = {}) {
  globalThis.window = globalThis;
  if (typeof globalThis.performance === 'undefined') globalThis.performance = require('perf_hooks').performance;
  const original = console.log;
  if (options.quiet) console.log = () => {};
  for (const f of files) {
    vm.runInThisContext(fs.readFileSync(path.join(root, f), 'utf8'), { filename: f });
  }
  return { restore: () => { console.log = original; }, log: original };
}

module.exports = { pageScripts, loadScripts };

if (require.main === module) {
  const [root, page] = process.argv.slice(2);
  if (!root || !page) {
    console.error('usage: node load-page-scripts.js <repoRoot> <path/to/index.html>');
    process.exit(2);
  }
  for (const s of pageScripts(root, page)) {
    const tag = s.isModule ? 'ES module (import, do not vm-load)'
      : s.looksUi ? 'UI (skip in Node)'
      : s.isEntry ? 'page entry (read it for setup; skip)'
      : 'load';
    console.log(`${tag.padEnd(34)} ${s.file}`);
  }
}
