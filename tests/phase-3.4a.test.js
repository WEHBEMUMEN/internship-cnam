// Phase 3.4a: DEIM hyper-reduction (80/20 split) — page's own training at its default inputs, ROM vs full model at unseen loads.
const { report } = require('./lib/harness');
const { registerHyperRomTests } = require('./lib/hyper-rom');
registerHyperRomTests('3.4a', { className: 'DEIMBenchmarkApp', hyperMethod: 'deim' });
report();
