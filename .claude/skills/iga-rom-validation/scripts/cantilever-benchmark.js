#!/usr/bin/env node
/**
 * Cantilever benchmark for the shared nonlinear solver (app/shared/iga/iga-nonlinear.js, IGANonlinearSolver),
 * used by pages 3A, 3.2-3.5 and 4.x.
 *
 * For each load it reports, next to theory:
 *   - linear IGA tip deflection vs Timoshenko beam theory (checks assembly + mesh)
 *   - nonlinear IGA tip deflection vs the exact elastica (checks the geometric nonlinearity)
 *   - NL/linear ratio, elastica vs IGA: the sharpest check (shear deformation, absent from the elastica,
 *     cancels in the ratio); expect agreement within ~1% while strains stay small
 *   - Newton convergence (did every load step reach the tolerance?)
 *   - centreline stretch and root fibre strain (is the result physically meaningful?)
 *
 * Usage (from anywhere):
 *   node cantilever-benchmark.js <repoRoot> [--mesh page3a|fine] [--loads 10,100,500,2000]
 *        [--E 200000] [--nu 0.3] [--L 10] [--H 2] [--steps 20] [--iters 30]
 *
 * --mesh page3a reproduces iga-sim-3a's createCantileverBeam(10, 2): 4x2 quadratic elements,
 *   uniformly spaced control points, loads = two nodal forces at the tip corners (P = 2*load).
 * --mesh fine is a 40x4 cubic mesh with Greville-placed control points (discretisation error ~0.1%).
 */
const path = require('path');
const { loadScripts } = require('./load-page-scripts.js');
const { timoshenkoTip, elastica, bendingStiffness } = require('./beam-theory.js');

const args = Object.fromEntries(process.argv.slice(3).reduce((acc, a, i, arr) => (a.startsWith('--') ? acc.concat([[a.slice(2), arr[i + 1]]]) : acc), []));
const root = process.argv[2];
if (!root) { console.error('usage: node cantilever-benchmark.js <repoRoot> [options]'); process.exit(2); }
const E = +(args.E || 200000), nu = +(args.nu || 0.3), L = +(args.L || 10), H = +(args.H || 2), t = 1;
const loads = (args.loads || '10,100,500,2000,5000').split(',').map(Number);
const meshKind = args.mesh || 'fine';
const steps = +(args.steps || 20), iters = +(args.iters || 30);

const io = loadScripts(root, ['app/shared/iga/nurbs-2d.js', 'app/shared/iga/iga-solver-2d.js', 'app/shared/iga/iga-nonlinear.js'], { quiet: true });

function greville(ne, ny, p) {
  const knots = (n) => [...Array(p + 1).fill(0), ...Array.from({ length: n - 1 }, (_, i) => (i + 1) / n), ...Array(p + 1).fill(1)];
  const U = knots(ne), V = knots(ny);
  const g = (K, i) => K.slice(i + 1, i + p + 1).reduce((a, b) => a + b, 0) / p;
  const nU = U.length - p - 1, nV = V.length - p - 1, controlPoints = [], weights = [];
  for (let i = 0; i < nU; i++) { controlPoints[i] = []; weights[i] = []; for (let j = 0; j < nV; j++) { controlPoints[i][j] = { x: g(U, i) * L, y: g(V, j) * H, z: 0 }; weights[i][j] = 1; } }
  return { p, q: p, U, V, controlPoints, weights };
}
function page3a() {
  const controlPoints = [], weights = [];
  for (let i = 0; i < 6; i++) { controlPoints[i] = []; weights[i] = []; for (let j = 0; j < 4; j++) { controlPoints[i][j] = { x: i / 5 * L, y: j / 3 * H, z: 0 }; weights[i][j] = 1; } }
  return { p: 2, q: 2, U: [0, 0, 0, 0.25, 0.5, 0.75, 1, 1, 1], V: [0, 0, 0, 0.5, 1, 1, 1], controlPoints, weights };
}
const patch = meshKind === 'page3a' ? page3a() : greville(40, 4, 3);
const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length;
const bcs = []; for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'both', value: 0 });

function solve(load, nonlinear) {
  const s = new IGANonlinearSolver(new NURBS2D());
  s._debugMath = false; s.E = E; s.nu = nu;               // analysisType defaults to plane strain
  // IGANonlinearSolver only applies loads with type: 'nodal'
  const ld = [{ type: 'nodal', i: nU - 1, j: nV - 1, fx: 0, fy: -load }, { type: 'nodal', i: nU - 1, j: 0, fx: 0, fy: -load }];
  return s.solveNonlinear(patch, bcs, ld, nonlinear ? { iterations: iters, tolerance: 1e-5, steps } : { iterations: 1, steps: 1, isLinear: true });
}
function converged(res) {
  if (res.diverged) return false;
  for (let st = 1; st <= steps; st++) {
    const h = res.residualHistory.filter(x => x.step === st);       // entries are { step, iter, norm }
    if (!h.length || h[h.length - 1].norm >= 1e-5) return false;
  }
  return true;
}
const tipV = (u) => -(u[((nU - 1) * nV) * 2 + 1] + u[((nU - 1) * nV + nV - 1) * 2 + 1]) / 2;
const tipU = (u) => -(u[((nU - 1) * nV) * 2] + u[((nU - 1) * nV + nV - 1) * 2]) / 2;
function rowLength(u, j) {
  let s = 0;
  for (let i = 1; i < nU; i++) {
    const a = (i - 1) * nV + j, b = i * nV + j, A = patch.controlPoints[i - 1][j], B = patch.controlPoints[i][j];
    s += Math.hypot(B.x + u[2 * b] - A.x - u[2 * a], B.y + u[2 * b + 1] - A.y - u[2 * a + 1]);
  }
  return s;
}
function rootStrain(u, j) {                                           // engineering strain of the first control-polygon segment
  const a = j, b = nV + j, A = patch.controlPoints[0][j], B = patch.controlPoints[1][j];
  const L0 = Math.hypot(B.x - A.x, B.y - A.y);
  return Math.hypot(B.x + u[2 * b] - A.x - u[2 * a], B.y + u[2 * b + 1] - A.y - u[2 * a + 1]) / L0 - 1;
}

io.restore();
const EI = bendingStiffness({ E, nu, H, t, planeStrain: true });
console.log(`mesh=${meshKind} (${nU}x${nV} control points), E=${E}, nu=${nu}, L=${L}, H=${H}, plane strain, EI=${EI.toFixed(0)}, steps=${steps}, iters=${iters}`);
console.log('load   alpha | linear: theory   IGA  | nonlinear: elastica v   IGA v   (elastica u  IGA u) | NL/lin ratio: elastica  IGA | conv | stretch  root strain');
const mid = Math.floor(nV / 2);
for (const load of loads) {
  const P = 2 * load, alpha = P * L * L / EI;
  const lin = solve(load, false), nl = solve(load, true), ex = elastica(P, L, EI);
  const stretch = rowLength(nl.u, mid) / rowLength(new Float64Array(nl.u.length), mid);
  const eps = Math.max(Math.abs(rootStrain(nl.u, 0)), Math.abs(rootStrain(nl.u, nV - 1)));
  const ratioEx = ex.v / (P * L ** 3 / (3 * EI)), ratioIga = tipV(nl.u) / tipV(lin.u);
  const flag = eps > 0.05 ? '  <- strain > 5%: outside small-strain (SVK) validity' : eps > 0.0012 ? '  (above steel yield ~0.12%)' : '';
  console.log(`${String(load).padStart(5)} ${alpha.toFixed(2).padStart(6)} | ${timoshenkoTip({ P, L, E, nu, H, t, planeStrain: true }).toFixed(4).padStart(9)} ${tipV(lin.u).toFixed(4).padStart(8)} | ${ex.v.toFixed(4).padStart(10)} ${tipV(nl.u).toFixed(4).padStart(8)}   (${ex.u.toFixed(4)} ${tipU(nl.u).toFixed(4)}) | ${ratioEx.toFixed(4).padStart(9)} ${ratioIga.toFixed(4).padStart(7)} | ${converged(nl) ? ' yes' : '  NO'} | ${stretch.toFixed(3).padStart(6)}  ${(100 * eps).toFixed(2).padStart(6)}%${flag}`);
}
