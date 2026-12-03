// Phase 5.2 (cantilever with a Gaussian notch, shape parameters μ, r, L; linear POD + ECSW): applied load, reduced vs full.
const { report } = require('./lib/harness');
const { registerPodGeometryTests } = require('./lib/pod-geometry');
registerPodGeometryTests('5.2', {
    geometry: (app, s) => app.factory.generateNotchedBeam(s.L, app.params.H, s.mu, s.r),
    unseen: { mu: 4.0, r: 0.32, L: 11 },
    ecsw: true,
    endLoadCheck: true,
});
report();
