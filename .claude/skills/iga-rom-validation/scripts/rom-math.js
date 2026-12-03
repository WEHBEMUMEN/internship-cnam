/**
 * Small, dependency-free ROM utilities (CommonJS):
 *   pod(snapshots, k)              POD by the method of snapshots -> { Phi, energy, sigma2 }
 *   symmetricEigen(A)              cyclic Jacobi for small symmetric matrices
 *   nnls(columns, b, tolRel)       Lawson-Hanson NNLS, columns-major A; stops at ||Aw-b|| <= tolRel ||b||
 *   ecswWeights(Phi, snapshots, elementForce, nElements, tolRel)
 *                                  builds G (Phi^T f_e(u_s) stacked over snapshots) and solves NNLS
 *   errors(a, ref)                 { relL2, maxOfPeak } in percent, for two time series
 *
 * The same POD / NNLS code is used inside iga-sim-5.3b's MappingSolver.trainECSW, so results agree.
 */

function symmetricEigen(A) {
  const n = A.length, a = A.map(r => Array.from(r));
  const V = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i][j] ** 2;
    if (off < 1e-30) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
      const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
      for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
      for (let k = 0; k < n; k++) { const x = V[k][p], y = V[k][q]; V[k][p] = c * x - s * y; V[k][q] = s * x + c * y; }
    }
  }
  return { values: a.map((r, i) => r[i]), vectors: V };
}

function pod(snapshots, k) {
  const ns = snapshots.length, nd = snapshots[0].length;
  const C = snapshots.map(a => snapshots.map(b => { let s = 0; for (let i = 0; i < nd; i++) s += a[i] * b[i]; return s; }));
  const { values, vectors } = symmetricEigen(C);
  const order = values.map((v, i) => [v, i]).sort((x, y) => y[0] - x[0]);
  const total = order.reduce((acc, [v]) => acc + Math.max(v, 0), 0) || 1;
  const Phi = [];
  let captured = 0;
  for (let m = 0; m < Math.min(k, ns); m++) {
    const [lam, j] = order[m];
    if (lam <= 1e-14 * total) break;
    const phi = new Float64Array(nd);
    for (let s = 0; s < ns; s++) for (let i = 0; i < nd; i++) phi[i] += vectors[s][j] * snapshots[s][i];
    const nrm = Math.sqrt(phi.reduce((acc, x) => acc + x * x, 0));
    for (let i = 0; i < nd; i++) phi[i] /= nrm;
    Phi.push(phi);
    captured += lam;
  }
  return { Phi, energy: captured / total, sigma2: order.map(([v]) => v) };
}

function nnls(columns, b, tolRel = 1e-4, maxIter = 200) {
  const n = columns.length, m = b.length, w = new Float64Array(n), P = new Set();
  const dot = (x, y) => { let s = 0; for (let i = 0; i < m; i++) s += x[i] * y[i]; return s; };
  const resid = () => { const r = Float64Array.from(b); for (const j of P) for (let i = 0; i < m; i++) r[i] -= w[j] * columns[j][i]; return r; };
  const nrm = (x) => Math.sqrt(dot(x, x));
  const lsq = (idx) => {
    const k = idx.length, A = idx.map(p => idx.map(q => dot(columns[p], columns[q]))), y = idx.map(p => dot(columns[p], b));
    for (let i = 0; i < k; i++) {
      let piv = i; for (let r = i + 1; r < k; r++) if (Math.abs(A[r][i]) > Math.abs(A[piv][i])) piv = r;
      [A[i], A[piv]] = [A[piv], A[i]]; [y[i], y[piv]] = [y[piv], y[i]];
      for (let r = i + 1; r < k; r++) { const f = A[r][i] / A[i][i]; for (let c = i; c < k; c++) A[r][c] -= f * A[i][c]; y[r] -= f * y[i]; }
    }
    const z = new Array(k).fill(0);
    for (let i = k - 1; i >= 0; i--) { let s = y[i]; for (let c = i + 1; c < k; c++) s -= A[i][c] * z[c]; z[i] = s / A[i][i]; }
    return z;
  };
  const bn = nrm(b) || 1;
  for (let outer = 0; outer < maxIter; outer++) {
    const r = resid();
    if (nrm(r) <= tolRel * bn) break;
    let best = -1, g = 0;
    for (let j = 0; j < n; j++) if (!P.has(j)) { const v = dot(columns[j], r); if (v > g) { g = v; best = j; } }
    if (best < 0) break;
    P.add(best);
    for (let inner = 0; inner < maxIter; inner++) {
      const idx = [...P], z = lsq(idx);
      if (z.every(v => v > 0)) { idx.forEach((j, i) => { w[j] = z[i]; }); break; }
      let alpha = Infinity;
      idx.forEach((j, i) => { if (z[i] <= 0) alpha = Math.min(alpha, w[j] / (w[j] - z[i])); });
      idx.forEach((j, i) => { w[j] += alpha * (z[i] - w[j]); if (w[j] <= 1e-14) { w[j] = 0; P.delete(j); } });
    }
  }
  return { w, relResidual: nrm(resid()) / bn };
}

/** elementForce(u, e) must return the full-length internal force vector of element e at displacement u. */
function ecswWeights(Phi, snapshots, elementForce, nElements, tolRel = 1e-4) {
  const columns = [];
  for (let e = 0; e < nElements; e++) {
    const col = [];
    for (const u of snapshots) {
      const fe = elementForce(u, e);
      for (const phi of Phi) { let v = 0; for (let i = 0; i < fe.length; i++) v += phi[i] * fe[i]; col.push(v); }
    }
    columns.push(Float64Array.from(col));
  }
  const b = new Float64Array(columns[0].length);
  for (const c of columns) for (let i = 0; i < b.length; i++) b[i] += c[i];
  const { w, relResidual } = nnls(columns, b, tolRel);
  const elements = [], weights = [];
  w.forEach((x, e) => { if (x > 0) { elements.push(e); weights.push(x); } });
  return { elements, weights, relResidual };
}

function errors(a, ref) {
  let num = 0, den = 0;
  const n = Math.min(a.length, ref.length);
  for (let k = 0; k < n; k++) { num += (a[k] - ref[k]) ** 2; den += ref[k] ** 2; }
  const peak = Math.max(...ref.slice(0, n).map(Math.abs)) || 1;
  let mx = 0;
  for (let k = 0; k < n; k++) mx = Math.max(mx, Math.abs(a[k] - ref[k]));
  return { relL2: 100 * Math.sqrt(num / (den || 1)), maxOfPeak: 100 * mx / peak };
}

module.exports = { symmetricEigen, pod, nnls, ecswWeights, errors };
