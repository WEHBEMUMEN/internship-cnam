# Developer tools

Scripts for debugging. The deployed pages do not load them.

## `debug-solver.js`
Runs the Phase 2 IGA solver (linear + nonlinear) on the preset sheet in Node and prints max deflection and the Newton residual history.

```bash
node tools/debug-solver.js
```

## `diagnostics/`
Browser console helpers. Load one into a running simulation page from the DevTools console:

```js
const s = document.createElement('script');
s.src = '/tools/diagnostics/<file>.js';
document.body.appendChild(s);
```

| File | Use with | Then run |
|------|----------|----------|
| `deim-force-mirror.js` | Phases 3.4a, 3.5a, 3.5b, 3.5c (after training) | `app.runDiagnostic()`, using the page's `DEIMBenchmarkApp` instance |
| `stress-2b2.js` | Phase 2b2 (after an analysis in Stress mode) | `debugStress2()` |
