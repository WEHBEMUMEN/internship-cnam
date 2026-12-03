/**
 * Reduced-order-model helpers for the tests, independent of the page code.
 *  pod(snaps, k)       POD by the method of snapshots (Jacobi eigen-decomposition of SᵀS)
 *  project(K, Phi)     Galerkin reduced matrix ΦᵀKΦ (Phi given as an array of mode vectors)
 *  expand(Phi, q)      u = Φ q
 *  reduceVec(Phi, f)   Φᵀ f
 */
function pod(snaps, k) {
    const m = snaps.length;
    const C = Array.from({ length: m }, (_, i) => Array.from({ length: m }, (_, j) => {
        let s = 0; const a = snaps[i], b = snaps[j];
        for (let r = 0; r < a.length; r++) s += a[r] * b[r];
        return s;
    }));
    const V = Array.from({ length: m }, (_, i) => Array.from({ length: m }, (_, j) => +(i === j)));
    for (let sweep = 0; sweep < 100; sweep++) {
        let off = 0;
        for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) off += C[i][j] ** 2;
        if (off < 1e-30 * (C[0][0] ** 2 + 1e-300)) break;
        for (let p = 0; p < m; p++) for (let q = p + 1; q < m; q++) {
            if (Math.abs(C[p][q]) < 1e-300) continue;
            const th = 0.5 * Math.atan2(2 * C[p][q], C[q][q] - C[p][p]), c = Math.cos(th), s = Math.sin(th);
            for (let r = 0; r < m; r++) { const a = C[r][p], b = C[r][q]; C[r][p] = c * a - s * b; C[r][q] = s * a + c * b; }
            for (let r = 0; r < m; r++) { const a = C[p][r], b = C[q][r]; C[p][r] = c * a - s * b; C[q][r] = s * a + c * b; }
            for (let r = 0; r < m; r++) { const a = V[r][p], b = V[r][q]; V[r][p] = c * a - s * b; V[r][q] = s * a + c * b; }
        }
    }
    const order = [...Array(m).keys()].sort((a, b) => C[b][b] - C[a][a]);
    const lam = order.map(i => Math.max(C[i][i], 0)), tot = lam.reduce((a, b) => a + b, 0);
    const modes = order.slice(0, k).map(col => {
        const v = new Float64Array(snaps[0].length);
        for (let j = 0; j < m; j++) for (let r = 0; r < v.length; r++) v[r] += snaps[j][r] * V[j][col];
        let n = 0; for (const x of v) n += x * x; n = Math.sqrt(n);
        return v.map(x => x / n);
    });
    let acc = 0;
    return { modes, energy: lam.map(l => (acc += l) / tot) };
}

function project(K, Phi) {
    const k = Phi.length, n = K.length;
    const KP = Phi.map(ph => { const o = new Float64Array(n); for (let i = 0; i < n; i++) { let s = 0; const row = K[i]; for (let j = 0; j < n; j++) s += row[j] * ph[j]; o[i] = s; } return o; });
    return Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => { let s = 0; for (let i = 0; i < n; i++) s += Phi[a][i] * KP[b][i]; return s; }));
}

function expand(Phi, q) { const u = new Float64Array(Phi[0].length); Phi.forEach((ph, a) => { for (let i = 0; i < u.length; i++) u[i] += ph[i] * q[a]; }); return u; }
function reduceVec(Phi, f) { return Phi.map(ph => { let s = 0; for (let i = 0; i < ph.length; i++) s += ph[i] * f[i]; return s; }); }

module.exports = { pod, project, expand, reduceVec };
