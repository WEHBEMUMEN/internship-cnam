#!/usr/bin/env node
/**
 * ROM vs FOM check for Phase 5.3b (MappingSolver): runs the page's own solver headless and compares the
 * Galerkin and ECSW reduced models against the mapped full-order model on settings the ROM was NOT trained on.
 *
 *   node rom-vs-fom-53b.js <repoRoot> [--steps 120] [--quick]
 *
 * Use it as the template for other pages (4.1a/4.1b ECSW, 5.1x/5.2 POD): keep the structure
 * (same scenario -> FOM trace vs ROM traces -> errors()), swap the loader file list, solver API and probe DOF.
 *
 * Notes on the 5.3b API (verified):
 *   - setting solver.mu / solver.r calls handleGeometryParameterChange() -> retrains the ROM, like the sliders do
 *   - stepDynamics(mu, r, runNaive, runMapped): pass runNaive=false to skip the naive FOM (it matches the mapped
 *     FOM within ~1%) and halve the run time
 *   - mappedSolverType: 'FOM' | 'Galerkin' | 'ECSW'
 */
const { loadScripts } = require('./load-page-scripts.js');
const { errors } = require('./rom-math.js');

const root = process.argv[2];
if (!root) { console.error('usage: node rom-vs-fom-53b.js <repoRoot> [--steps N] [--quick]'); process.exit(2); }
const argv = process.argv.slice(3);
const steps = +(argv[argv.indexOf('--steps') + 1] || 0) || (argv.includes('--quick') ? 60 : 120);

const io = loadScripts(root, [
  'app/shared/iga/nurbs-2d.js',
  'app/shared/iga/iga-solver-2d.js',
  'app/shared/phase-5/plate-hole/geometry-factory.js',
  'app/simulations/iga-sim-5.3b/src/core/solver.js',
], { quiet: true });

function make(type, c) {
  const s = new MappingSolver(new NURBS2D());
  s.initializeReference(0, 0);
  s.mu = c.mu; s.r = c.r;                       // retrains for this geometry (as the UI sliders do)
  s.forceAmp = c.amp; s.forceFreq = c.freq;
  s.mappedSolverType = type; s.useECSW = type === 'ECSW';
  return s;
}
function trace(s) {
  const nU = s.referencePatch.controlPoints.length, nV = s.referencePatch.controlPoints[0].length;
  const tip = ((nU - 1) * nV + 1) * 2 + 1;     // free-end mid-height control point, y-dof
  const out = [];
  for (let k = 0; k < steps; k++) { s.stepDynamics(s.mu, s.r, false, true); out.push(s.uMapped[tip]); }
  return out;
}

const cases = [
  { name: 'default (150, 1.2)', mu: 5.0, r: 0.3, amp: 150, freq: 1.2 },
  { name: 'strong+fast (300, 2.5)', mu: 5.0, r: 0.3, amp: 300, freq: 2.5 },
  { name: 'weak+slow (50, 0.5)', mu: 5.0, r: 0.3, amp: 50, freq: 0.5 },
  { name: 'deep notch mu=3.5 r=0.6', mu: 3.5, r: 0.6, amp: 200, freq: 1.8 },
];
const rows = [];
let worst = 0;
for (const c of argv.includes('--quick') ? cases.slice(0, 2) : cases) {
  const fom = trace(make('FOM', c));
  const sg = make('Galerkin', c), gal = trace(sg);
  const se = make('ECSW', c), ec = trace(se);
  const eg = errors(gal, fom), ee = errors(ec, fom);
  worst = Math.max(worst, eg.maxOfPeak, ee.maxOfPeak);
  rows.push(`${c.name.padEnd(24)} | Galerkin ${eg.relL2.toFixed(2).padStart(6)}% / ${eg.maxOfPeak.toFixed(2).padStart(6)}% | ECSW ${ee.relL2.toFixed(2).padStart(6)}% / ${ee.maxOfPeak.toFixed(2).padStart(6)}% | ECSW elements ${se.ecswElements.length}/${se.precomputedGauss.length} | modes ${se.Phi.length}`);
}
io.restore();
console.log(`steps=${steps} (dt=0.05). Errors vs mapped FOM at the tip: relative L2 / max (% of peak)`);
rows.forEach(r => console.log(r));
console.log(worst < 2 ? `PASS worst max error ${worst.toFixed(2)}% (< 2%)` : `FAIL worst max error ${worst.toFixed(2)}% (>= 2%)`);
process.exit(worst < 2 ? 0 : 1);
