/**
 * Physics model: builds the problem and runs the solver. No DOM access here, so this
 * file can also be run and tested in Node.
 */
import { NURBS2D, NURBSPresets, IGA2DSolver } from '../../../../shared/iga/index.js';

export const DEFAULTS = { E: 200000, nu: 0.3, load: -5000 };

/** Cantilever sheet: left edge clamped, point load at the middle of the right edge. */
export function solveCantilever({ E, nu, load } = DEFAULTS) {
    const engine = new NURBS2D();
    const solver = new IGA2DSolver(engine);
    solver.E = E;
    solver.nu = nu;

    const patch = NURBSPresets.generateSheet();
    const nU = patch.controlPoints.length;
    const nV = patch.controlPoints[0].length;

    const bcs = [];
    for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'both', value: 0 });
    const loads = [{ i: nU - 1, j: Math.floor(nV / 2), fx: 0, fy: load }];

    const t0 = performance.now();
    const u = solver.solve(patch, bcs, loads);
    const ms = performance.now() - t0;

    let maxDisp = 0;
    for (let k = 0; k < u.length; k += 2) maxDisp = Math.max(maxDisp, Math.hypot(u[k], u[k + 1]));

    return { patch, u, maxDisp, ms, dofs: u.length };
}
