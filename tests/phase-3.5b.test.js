// Phase 3.5b: Unassembled DEIM with sample and degree controls — page's own training at its default inputs, ROM vs full model at unseen loads.
const { report } = require('./lib/harness');
const { registerHyperRomTests } = require('./lib/hyper-rom');
registerHyperRomTests('3.5b', { className: 'DEIMBenchmarkApp', hyperMethod: 'deim' });
report();
