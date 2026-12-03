/**
 * Cantilever benchmark setup shared by the solver tests: clamped at x = 0, parabolic shear traction with
 * resultant P (downwards) on x = L, integrated consistently with the edge basis.
 * Requires NURBS2D, NURBSPresets and RefineUtils to be loaded as globals.
 */
function cantileverSetup(engine, { L = 10, H = 1, p = 3, h = 3, P = 1 }) {
    const patch = RefineUtils.apply(engine, NURBSPresets.generateCantilever(L, H), { p, h });
    const nU = patch.controlPoints.length, nV = patch.controlPoints[0].length;
    const bcs = [];
    for (let j = 0; j < nV; j++) bcs.push({ i: 0, j, axis: 'both', value: 0 });
    const Vk = [...new Set(patch.V)];
    const g = [-0.9061798459, -0.5384693101, 0, 0.5384693101, 0.9061798459], gw = [0.2369268851, 0.4786286705, 0.5688888889, 0.4786286705, 0.2369268851];
    const edge = (v) => {
        let W = 0; const N = [];
        for (let j = 0; j < nV; j++) { N[j] = engine.basis1D(j, patch.q, patch.V, Math.min(v, 1 - 1e-12)) * patch.weights[nU - 1][j]; W += N[j]; }
        let y = 0; for (let j = 0; j < nV; j++) { N[j] /= W; y += N[j] * patch.controlPoints[nU - 1][j].y; }
        return { N, y };
    };
    const fy = new Float64Array(nV);
    for (let e = 0; e < Vk.length - 1; e++) for (let k = 0; k < 5; k++) {
        const v = (Vk[e] + Vk[e + 1]) / 2 + (Vk[e + 1] - Vk[e]) / 2 * g[k], wq = gw[k] * (Vk[e + 1] - Vk[e]) / 2;
        const a = edge(v), b = edge(v + 1e-6), dy = (b.y - a.y) / 1e-6;
        const tau = 1.5 * P / H * (1 - (2 * a.y / H - 1) ** 2);
        for (let j = 0; j < nV; j++) fy[j] += a.N[j] * tau * dy * wq;
    }
    const loads = [];
    for (let j = 0; j < nV; j++) loads.push({ type: 'nodal', i: nU - 1, j, fx: 0, fy: -fy[j] });
    const tipV = (u) => { let v = 0; for (let j = 0; j < nV; j++) v += u[((nU - 1) * nV + j) * 2 + 1]; return v / nV; };
    return { patch, bcs, loads, nU, nV, tipV };
}

module.exports = { cantileverSetup };
