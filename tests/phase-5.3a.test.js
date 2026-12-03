// Phase 5.3a (plate with a shape-parametrised notch, MappingSolver): pullback and reduced models vs full models.
const { report } = require('./lib/harness');
const { registerMappingTests } = require('./lib/mapping');
registerMappingTests('5.3a', { rom: true, geometryRetrains: true });
report();
