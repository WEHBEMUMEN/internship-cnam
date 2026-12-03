// Phase 3.5c: ECSW hyper-reduction — page's own training at its default inputs, ROM vs full model at unseen loads.
const { report } = require('./lib/harness');
const { registerHyperRomTests } = require('./lib/hyper-rom');
registerHyperRomTests('3.5c', { className: 'DEIMBenchmarkApp', hyperMethod: 'ecsw' });
report();
