// Phase 5.1b (quarter plate with a hole, shape parameters R, L1, L2; linear POD + ECSW): full model vs Kirsch, reduced vs full.
const { report } = require('./lib/harness');
const { registerPodGeometryTests } = require('./lib/pod-geometry');
registerPodGeometryTests('5.1b', {
    geometry: (app, s) => app.factory.generateNotchPlate(s.R, s.L1, s.L2),
    kirschShape: { R: 1.6, L1: 6, L2: 8 },
    unseen: { R: 1.1, L1: 5, L2: 9 },
    ecsw: true,
});
report();
