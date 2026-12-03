// Phase 3.5a: DEIM with sample controls — page's own training at its default inputs, ROM vs full model at unseen loads.
const { report } = require('./lib/harness');
const { registerHyperRomTests } = require('./lib/hyper-rom');
registerHyperRomTests('3.5a', { className: 'DEIMBenchmarkApp', hyperMethod: 'deim' });
report();
