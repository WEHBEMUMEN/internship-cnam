// Phase 5.3 (plate with a shape-parametrised notch, MappingSolver): pullback and reduced models vs full models.
const { report } = require('./lib/harness');
const { registerMappingTests } = require('./lib/mapping');
registerMappingTests('5.3', { rom: false, geometryRetrains: false });
report();
