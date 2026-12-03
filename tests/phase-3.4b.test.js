// Phase 3.4b: Unassembled DEIM — page's own training at its default inputs, ROM vs full model at unseen loads.
const { report } = require('./lib/harness');
const { registerHyperRomTests } = require('./lib/hyper-rom');
registerHyperRomTests('3.4b', { className: 'UDEIMBenchmarkApp', hyperMethod: 'deim' });
report();
