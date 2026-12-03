const { registerHyperRomTests } = require('./lib/hyper-rom');
registerHyperRomTests('3.4c', { className: 'DEIMBenchmarkApp', hyperMethod: 'deim', label: 'ecsw' });
require('./lib/harness').report();
