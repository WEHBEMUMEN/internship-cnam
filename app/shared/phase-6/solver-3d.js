/**
 * Phase 6 / 6a — 3D isogeometric linear elasticity with POD-Galerkin and ECSW hyper-reduction.
 *
 *   Model    trivariate B-spline solid (patch from GeometryFactory3D), small-strain isotropic elasticity,
 *            control points of the root face (u = 0) clamped, uniform shear traction on the free end (u = 1)
 *            with resultant P in −y.
 *   6a       notch through the pullback map x = Φ(X; μ, r) (evaluatePullbackMapping): the solve stays on the
 *            reference patch and the map enters through its Jacobian, J = DΦ(X) · ∂X/∂ξ.
 *   Full     banded Cholesky on the free DOFs.
 *   POD      method of snapshots. Training set: 6 — six independent load cases on the default geometry;
 *            6a — the end load on a 3 × 3 grid of notch settings (μ, r).
 *   ECSW     element weights w ≥ 0 from non-negative least squares (Lawson–Hanson), so that
 *            Σ_e w_e Φ_eᵀ K_e u_s,e matches Φᵀ K u_s for every training snapshot to the tolerance;
 *            online, K_r = Σ_active w_e Φ_eᵀ K_e(μ) Φ_e.
 *
 * Element numbering e = i + nu·(j + nv·k) (i along u), as the ECSW highlight in visuals-3d.js expects.
 * Replaces the earlier stand-in, whose "full model" wrote a fixed field after a timing loop.
 */
class Solver3D {
    constructor(patch, options = {}) {
        this.patch = patch;
        this.E = 210000.0;     // MPa
        this.nu = 0.3;
        this.P = 400.0;        // N, end load (−y)
        this.notch = !!options.notch;

        const { nU, nV, nW } = patch;
        this.nDofs = nU * nV * nW * 3;
        this.uFull = new Float64Array(this.nDofs);
        this.stresses = new Float64Array(nU * nV * nW);
        this.peakStress = 0;
        this.maxDisplacement = 0;

        // notch (6a): position along x, depth; σ is a lower bound on the notch width
        this._mu = 5.0;
        this._r = this.notch ? 0.4 : 0.0;
        this.sigma = 0.4;
        this.domainRepresentation = 'physical';

        this.podModes = 4;
        this.ecswTolerance = 1e-3;
        this.Phi = null;              // [k][nDofs]
        this.ecswWeights = null;      // Float64Array(nElements), 0 for inactive
        this.ecswElements = [];
        this.solverMode = 'hyper_ecsw';
        this.fomTimeMs = null;        // measured during training, for the speed-up shown

        this._setupMesh();
    }

    get mu() { return this._mu; }
    set mu(val) { if (this._mu !== val) { this._mu = val; this.handleShapeParameterChange(); } }
    get r() { return this._r; }
    set r(val) { if (this._r !== val) { this._r = val; this.handleShapeParameterChange(); } }

    // The ROM is trained once over a grid of notch settings; moving a slider only changes the online solve.
    handleShapeParameterChange() { }

    // ── geometry ───────────────────────────────────────────────────────────────────────────────────────
    _dims() {
        const d = this.patch.dimensions || {};
        return { L: d.L || 10, H: d.H || 2, W: d.W || 2 };
    }

    /** Pullback map Φ(X; μ, r): reference point (x along the beam, y and z measured from the centre line). */
    evaluatePullbackMapping(hx, hy, hz) {
        const { H, W } = this._dims();
        const s = Math.max(this._r, this.sigma), d = hx - this._mu;
        const disp = this._r * Math.exp(-0.5 * (d / s) ** 2);
        return { x: hx, y: hy * (1 - 2 * disp / H), z: hz * (1 - disp / W) };
    }

    /** Jacobian of the pullback map at (hx, hy, hz), same centred coordinates. */
    _mappingJacobian(hx, hy, hz) {
        const { H, W } = this._dims();
        const s = Math.max(this._r, this.sigma), d = hx - this._mu;
        const disp = this._r * Math.exp(-0.5 * (d / s) ** 2), ddisp = -disp * d / (s * s);
        const sy = 1 - 2 * disp / H, sz = 1 - disp / W;
        return [[1, 0, 0], [hy * (-2 * ddisp / H), sy, 0], [hz * (-ddisp / W), 0, sz]];
    }

    // ── B-spline basis ─────────────────────────────────────────────────────────────────────────────────
    /** Non-zero basis functions and first derivatives at u (Piegl & Tiller A2.1 / A2.3). */
    static basis1D(u, p, knot) {
        const n = knot.length - p - 2;
        let span;
        if (u >= knot[n + 1]) span = n;
        else { span = p; while (span < n && u >= knot[span + 1]) span++; }
        const ndu = Array.from({ length: p + 1 }, () => new Float64Array(p + 1));
        const left = new Float64Array(p + 1), right = new Float64Array(p + 1);
        ndu[0][0] = 1;
        for (let j = 1; j <= p; j++) {
            left[j] = u - knot[span + 1 - j]; right[j] = knot[span + j] - u;
            let saved = 0;
            for (let r = 0; r < j; r++) {
                ndu[j][r] = right[r + 1] + left[j - r];
                const temp = ndu[r][j - 1] / ndu[j][r];
                ndu[r][j] = saved + right[r + 1] * temp;
                saved = left[j - r] * temp;
            }
            ndu[j][j] = saved;
        }
        const N = new Float64Array(p + 1), dN = new Float64Array(p + 1);
        for (let r = 0; r <= p; r++) N[r] = ndu[r][p];
        if (p > 0) for (let r = 0; r <= p; r++) {
            const a = r >= 1 ? ndu[r - 1][p - 1] / ndu[p][r - 1] : 0;
            const b = r <= p - 1 ? ndu[r][p - 1] / ndu[p][r] : 0;
            dN[r] = p * (a - b);
        }
        return { span, N, dN };
    }

    _setupMesh() {
        const { p, q, r, knotU, knotV, knotW } = this.patch;
        const spans = (knot) => { const s = []; for (let i = 0; i < knot.length - 1; i++) if (knot[i + 1] > knot[i]) s.push([knot[i], knot[i + 1]]); return s; };
        this.spansU = spans(knotU); this.spansV = spans(knotV); this.spansW = spans(knotW);
        this.ne = [this.spansU.length, this.spansV.length, this.spansW.length];
        this.nElements = this.ne[0] * this.ne[1] * this.ne[2];
        // 3 Gauss points per direction integrate the box exactly (p = 2). With the notch, the map is a Gaussian
        // narrower than an element along x, so more points are used along u.
        const rule = (spanList, deg, knot, ng) => { const { pts, wts } = Solver3D.gaussLegendre(ng); return spanList.map(([a, b]) => pts.map((g, n) => {
            const x = (a + b) / 2 + g * (b - a) / 2;
            return { x, w: wts[n] * (b - a) / 2, ...Solver3D.basis1D(x, deg, knot) };
        })); };
        const ngU = this.gaussU || (this.notch ? 8 : p + 1);
        this.gU = rule(this.spansU, p, knotU, ngU); this.gV = rule(this.spansV, q, knotV, q + 1); this.gW = rule(this.spansW, r, knotW, r + 1);

        // clamped root face: every control point with i = 0
        const { nU, nV, nW } = this.patch;
        this.fixed = new Uint8Array(this.nDofs);
        for (let j = 0; j < nV; j++) for (let k = 0; k < nW; k++) for (let c = 0; c < 3; c++) this.fixed[this._dof(0, j, k, c)] = 1;
        this.freeIndex = new Int32Array(this.nDofs);
        let nf = 0;
        for (let d = 0; d < this.nDofs; d++) this.freeIndex[d] = this.fixed[d] ? -1 : nf++;
        this.nFree = nf;
        this.bandwidth = 3 * (p * nV * nW + q * nW + r) + 2;
    }

    _dof(i, j, k, c) { return (i * (this.patch.nV * this.patch.nW) + j * this.patch.nW + k) * 3 + c; }
    getDofIndices(i, j, k) { return [this._dof(i, j, k, 0), this._dof(i, j, k, 1), this._dof(i, j, k, 2)]; }

    _elementIJK(e) { const [nu, nv] = this.ne; return [e % nu, Math.floor(e / nu) % nv, Math.floor(e / (nu * nv))]; }

    /** Global DOFs of element e, in the local order used by _elementStiffness. */
    _elementDofs(e) {
        const { p, q, r } = this.patch, [ei, ej, ek] = this._elementIJK(e);
        const su = this.gU[ei][0].span, sv = this.gV[ej][0].span, sw = this.gW[ek][0].span;
        const dofs = [];
        for (let a = 0; a <= p; a++) for (let b = 0; b <= q; b++) for (let c = 0; c <= r; c++)
            for (let d = 0; d < 3; d++) dofs.push(this._dof(su - p + a, sv - q + b, sw - r + c, d));
        return dofs;
    }

    /**
     * Basis gradients in physical space and the integration weight at one point.
     * Nu/dNu etc are the non-zero 1D values for the spans (su, sv, sw).
     */
    _pointKinematics(Nu, dNu, Nv, dNv, Nw, dNw, su, sv, sw) {
        const { p, q, r, controlPoints } = this.patch, { H } = this._dims();
        const nb = (p + 1) * (q + 1) * (r + 1);
        const R = new Float64Array(nb), dR = new Float64Array(nb * 3);
        const X = [0, 0, 0], J = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
        let n = 0;
        for (let a = 0; a <= p; a++) for (let b = 0; b <= q; b++) for (let c = 0; c <= r; c++, n++) {
            const v = Nu[a] * Nv[b] * Nw[c], d0 = dNu[a] * Nv[b] * Nw[c], d1 = Nu[a] * dNv[b] * Nw[c], d2 = Nu[a] * Nv[b] * dNw[c];
            R[n] = v; dR[3 * n] = d0; dR[3 * n + 1] = d1; dR[3 * n + 2] = d2;
            const P = controlPoints[su - p + a][sv - q + b][sw - r + c], xyz = [P.x, P.y, P.z];
            for (let m = 0; m < 3; m++) { X[m] += v * xyz[m]; J[m][0] += d0 * xyz[m]; J[m][1] += d1 * xyz[m]; J[m][2] += d2 * xyz[m]; }
        }
        let Jp = J;
        if (this.notch && this._r > 0) {   // x = Φ(X): J = DΦ(X) · ∂X/∂ξ (y measured from the centre line)
            const D = this._mappingJacobian(X[0], X[1] - H / 2, X[2]);
            Jp = [0, 1, 2].map(a => [0, 1, 2].map(b => D[a][0] * J[0][b] + D[a][1] * J[1][b] + D[a][2] * J[2][b]));
        }
        const det = Jp[0][0] * (Jp[1][1] * Jp[2][2] - Jp[1][2] * Jp[2][1]) - Jp[0][1] * (Jp[1][0] * Jp[2][2] - Jp[1][2] * Jp[2][0]) + Jp[0][2] * (Jp[1][0] * Jp[2][1] - Jp[1][1] * Jp[2][0]);
        const inv = [
            [(Jp[1][1] * Jp[2][2] - Jp[1][2] * Jp[2][1]) / det, (Jp[0][2] * Jp[2][1] - Jp[0][1] * Jp[2][2]) / det, (Jp[0][1] * Jp[1][2] - Jp[0][2] * Jp[1][1]) / det],
            [(Jp[1][2] * Jp[2][0] - Jp[1][0] * Jp[2][2]) / det, (Jp[0][0] * Jp[2][2] - Jp[0][2] * Jp[2][0]) / det, (Jp[0][2] * Jp[1][0] - Jp[0][0] * Jp[1][2]) / det],
            [(Jp[1][0] * Jp[2][1] - Jp[1][1] * Jp[2][0]) / det, (Jp[0][1] * Jp[2][0] - Jp[0][0] * Jp[2][1]) / det, (Jp[0][0] * Jp[1][1] - Jp[0][1] * Jp[1][0]) / det],
        ];
        const G = new Float64Array(nb * 3);   // ∂R/∂x_m = Σ_b ∂R/∂ξ_b (J⁻¹)_bm
        for (let a = 0; a < nb; a++) for (let m = 0; m < 3; m++) G[3 * a + m] = dR[3 * a] * inv[0][m] + dR[3 * a + 1] * inv[1][m] + dR[3 * a + 2] * inv[2][m];
        return { R, G, det: Math.abs(det), X };
    }

    _lame() { const E = this.E, v = this.nu; return { lam: E * v / ((1 + v) * (1 - 2 * v)), mu: E / (2 * (1 + v)) }; }

    /** Element stiffness (dense, local DOF order of _elementDofs). */
    _elementStiffness(e) {
        const [ei, ej, ek] = this._elementIJK(e), { lam, mu } = this._lame();
        const { p, q, r } = this.patch, nb = (p + 1) * (q + 1) * (r + 1), nd = 3 * nb;
        const Ke = new Float64Array(nd * nd);
        for (const gu of this.gU[ei]) for (const gv of this.gV[ej]) for (const gw of this.gW[ek]) {
            const { G, det } = this._pointKinematics(gu.N, gu.dN, gv.N, gv.dN, gw.N, gw.dN, gu.span, gv.span, gw.span);
            const w = gu.w * gv.w * gw.w * det;
            for (let A = 0; A < nb; A++) {
                const ax = G[3 * A], ay = G[3 * A + 1], az = G[3 * A + 2];
                for (let B = A; B < nb; B++) {
                    const bx = G[3 * B], by = G[3 * B + 1], bz = G[3 * B + 2], dot = mu * (ax * bx + ay * by + az * bz);
                    const ga = [ax, ay, az], gb = [bx, by, bz];
                    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
                        // K_AB,ij = λ g_A,i g_B,j + μ g_A,j g_B,i + μ δ_ij g_A·g_B
                        const v = w * (lam * ga[i] * gb[j] + mu * ga[j] * gb[i] + (i === j ? dot : 0));
                        Ke[(3 * A + i) * nd + 3 * B + j] += v;
                        if (B !== A) Ke[(3 * B + j) * nd + 3 * A + i] += v;
                    }
                }
            }
        }
        return Ke;
    }

    /**
     * External force for a load case: uniform traction on a face. 'tipY' (the page load, resultant P in −y),
     * 'tipZ', 'axial', 'torsion' on the free end, 'topY' / 'sideZ' on the top and side faces.
     */
    _loadVector(kind = 'tipY') {
        const { p, q, r, nU, nV, nW, knotU, knotV, knotW } = this.patch, { H, W } = this._dims();
        const f = new Float64Array(this.nDofs);
        const face = { tipY: 'u1', tipZ: 'u1', axial: 'u1', torsion: 'u1', topY: 'v1', sideZ: 'w1' }[kind];
        const gp = [-Math.sqrt(3 / 5), 0, Math.sqrt(3 / 5)], gw = [5 / 9, 8 / 9, 5 / 9];
        const pts = (spans, deg, knot) => spans.flatMap(([a, b]) => gp.map((g, n) => ({ x: (a + b) / 2 + g * (b - a) / 2, w: gw[n] * (b - a) / 2 })));
        const fix = (val, deg, knot) => ({ x: val, w: 1, ...Solver3D.basis1D(val, deg, knot) });
        let A = 0;
        const contributions = [];
        const listU = face === 'u1' ? [fix(1, p, knotU)] : pts(this.spansU, p, knotU).map(o => ({ ...o, ...Solver3D.basis1D(o.x, p, knotU) }));
        const listV = face === 'v1' ? [fix(1, q, knotV)] : pts(this.spansV, q, knotV).map(o => ({ ...o, ...Solver3D.basis1D(o.x, q, knotV) }));
        const listW = face === 'w1' ? [fix(1, r, knotW)] : pts(this.spansW, r, knotW).map(o => ({ ...o, ...Solver3D.basis1D(o.x, r, knotW) }));
        for (const a of listU) for (const b of listV) for (const c of listW) {
            // area element |∂x/∂s × ∂x/∂t| on the face, through the (mapped) Jacobian
            const k = this._pointKinematicsWithJ(a, b, c);
            const cols = face === 'u1' ? [1, 2] : face === 'v1' ? [0, 2] : [0, 1];
            const t1 = [0, 1, 2].map(m => k.J[m][cols[0]]), t2 = [0, 1, 2].map(m => k.J[m][cols[1]]);
            const dA = Math.hypot(t1[1] * t2[2] - t1[2] * t2[1], t1[2] * t2[0] - t1[0] * t2[2], t1[0] * t2[1] - t1[1] * t2[0]) * a.w * b.w * c.w;
            A += dA;
            contributions.push({ a, b, c, dA, X: k.X });
        }
        for (const { a, b, c, dA, X } of contributions) {
            let t;
            if (kind === 'tipY' || kind === 'topY') t = [0, -1, 0];
            else if (kind === 'tipZ' || kind === 'sideZ') t = [0, 0, -1];
            else if (kind === 'axial') t = [1, 0, 0];
            else { const yc = X[1] - H / 2, zc = X[2]; t = [0, -zc / (H / 2), yc / (H / 2)]; }   // torsion
            const scale = this.P / A;
            for (let ia = 0; ia <= p; ia++) for (let ib = 0; ib <= q; ib++) for (let ic = 0; ic <= r; ic++) {
                const N = a.N[ia] * b.N[ib] * c.N[ic];
                if (!N) continue;
                for (let m = 0; m < 3; m++) f[this._dof(a.span - p + ia, b.span - q + ib, c.span - r + ic, m)] += N * t[m] * scale * dA;
            }
        }
        return f;
    }

    _pointKinematicsWithJ(a, b, c) {
        const { p, q, r, controlPoints } = this.patch, { H } = this._dims();
        const X = [0, 0, 0], J = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
        for (let ia = 0; ia <= p; ia++) for (let ib = 0; ib <= q; ib++) for (let ic = 0; ic <= r; ic++) {
            const P = controlPoints[a.span - p + ia][b.span - q + ib][c.span - r + ic], xyz = [P.x, P.y, P.z];
            const v = a.N[ia] * b.N[ib] * c.N[ic], d = [a.dN[ia] * b.N[ib] * c.N[ic], a.N[ia] * b.dN[ib] * c.N[ic], a.N[ia] * b.N[ib] * c.dN[ic]];
            for (let m = 0; m < 3; m++) { X[m] += v * xyz[m]; for (let n = 0; n < 3; n++) J[m][n] += d[n] * xyz[m]; }
        }
        if (this.notch && this._r > 0) {
            const D = this._mappingJacobian(X[0], X[1] - H / 2, X[2]);
            return { X, J: [0, 1, 2].map(m => [0, 1, 2].map(n => D[m][0] * J[0][n] + D[m][1] * J[1][n] + D[m][2] * J[2][n])) };
        }
        return { X, J };
    }

    // ── full model ─────────────────────────────────────────────────────────────────────────────────────
    _solveFull(f) {
        const n = this.nFree, bw = this.bandwidth, W = bw + 1;
        const Kb = new Float64Array(n * W);
        for (let e = 0; e < this.nElements; e++) {
            const Ke = this._elementStiffness(e), dofs = this._elementDofs(e), nd = dofs.length;
            for (let a = 0; a < nd; a++) {
                const I = this.freeIndex[dofs[a]];
                if (I < 0) continue;
                for (let b = 0; b < nd; b++) {
                    const Jx = this.freeIndex[dofs[b]];
                    if (Jx < I) continue;
                    Kb[I * W + (Jx - I)] += Ke[a * nd + b];
                }
            }
        }
        // banded Cholesky K = Uᵀ U (upper band stored row-wise)
        for (let i = 0; i < n; i++) {
            const jMax = Math.min(n - 1, i + bw);
            for (let j = i; j <= jMax; j++) {
                let s = Kb[i * W + (j - i)];
                for (let k = Math.max(0, j - bw); k < i; k++) s -= Kb[k * W + (i - k)] * Kb[k * W + (j - k)];
                if (j === i) {
                    if (!(s > 0)) throw new Error('Solver3D: stiffness matrix is not positive definite');
                    Kb[i * W] = Math.sqrt(s);
                } else Kb[i * W + (j - i)] = s / Kb[i * W];
            }
        }
        const y = new Float64Array(n);
        for (let d = 0; d < this.nDofs; d++) if (this.freeIndex[d] >= 0) y[this.freeIndex[d]] = f[d];
        for (let i = 0; i < n; i++) {   // Uᵀ y = f
            let s = y[i];
            for (let k = Math.max(0, i - bw); k < i; k++) s -= Kb[k * W + (i - k)] * y[k];
            y[i] = s / Kb[i * W];
        }
        for (let i = n - 1; i >= 0; i--) {   // U x = y
            let s = y[i];
            for (let j = i + 1; j <= Math.min(n - 1, i + bw); j++) s -= Kb[i * W + (j - i)] * y[j];
            y[i] = s / Kb[i * W];
        }
        const u = new Float64Array(this.nDofs);
        for (let d = 0; d < this.nDofs; d++) if (this.freeIndex[d] >= 0) u[d] = y[this.freeIndex[d]];
        return u;
    }

    solveFOM() {
        const t0 = Date.now();
        this.uFull = this._solveFull(this._loadVector('tipY'));
        if (this.fomTimeMs === null) this.fomTimeMs = Date.now() - t0;
    }

    // ── reduced models ─────────────────────────────────────────────────────────────────────────────────
    _reducedSolve(elements, weights) {
        const k = this.Phi.length, Kr = Array.from({ length: k }, () => new Float64Array(k));
        for (let n = 0; n < elements.length; n++) {
            const e = elements[n], w = weights ? weights[n] : 1, Ke = this._elementStiffness(e), dofs = this._elementDofs(e), nd = dofs.length;
            const Pe = dofs.map(d => this.Phi.map(m => m[d]));             // nd × k
            const KP = Array.from({ length: nd }, () => new Float64Array(k));
            for (let a = 0; a < nd; a++) for (let b = 0; b < nd; b++) { const v = Ke[a * nd + b]; if (v) for (let c = 0; c < k; c++) KP[a][c] += v * Pe[b][c]; }
            for (let a = 0; a < nd; a++) for (let i = 0; i < k; i++) { const pa = w * Pe[a][i]; if (pa) for (let c = 0; c < k; c++) Kr[i][c] += pa * KP[a][c]; }
        }
        const f = this._loadVector('tipY'), fr = this.Phi.map(m => m.reduce((s, x, d) => s + x * f[d], 0));
        const qr = Solver3D._solveDense(Kr.map(r => Array.from(r)), fr);
        const u = new Float64Array(this.nDofs);
        for (let i = 0; i < k; i++) for (let d = 0; d < this.nDofs; d++) u[d] += this.Phi[i][d] * qr[i];
        this.uFull = u;
    }

    /** POD-Galerkin: K_r = Φᵀ K Φ assembled over every element. */
    solveROM() {
        if (!this.Phi) this.trainECSW();
        this._reducedSolve(Array.from({ length: this.nElements }, (_, e) => e), null);
    }

    /** ECSW: K_r = Σ_active w_e Φ_eᵀ K_e Φ_e. */
    solveHyperECSW() {
        if (!this.Phi) this.trainECSW();
        this._reducedSolve(this.ecswElements, this.ecswElements.map(e => this.ecswWeights[e]));
    }

    /** Training snapshots: 6 — independent load cases; 6a — the end load on a grid of notch settings. */
    _trainingCases() {
        if (!this.notch) return ['tipY', 'tipZ', 'axial', 'torsion', 'topY', 'sideZ'].map(load => ({ load, mu: this._mu, r: this._r }));
        const cases = [];
        for (const mu of [2.5, 5.0, 7.5]) for (const r of [0.0, 0.4, 0.8]) cases.push({ load: 'tipY', mu, r });
        return cases;
    }

    trainECSW() {
        const mu0 = this._mu, r0 = this._r, cases = this._trainingCases();
        // 1. snapshots
        const snaps = cases.map(c => {
            this._mu = c.mu; this._r = c.r;
            const t0 = Date.now(), u = this._solveFull(this._loadVector(c.load));
            this.fomTimeMs = Date.now() - t0;
            return { ...c, u };
        });
        // 2. POD (method of snapshots)
        const S = snaps.length, C = Array.from({ length: S }, (_, i) => Array.from({ length: S }, (_, j) => snaps[i].u.reduce((s, x, d) => s + x * snaps[j].u[d], 0)));
        const { values, vectors } = Solver3D._symEig(C);
        const k = Math.min(this.podModes, S, values.filter(v => v > values[0] * 1e-12).length);
        this.Phi = [];
        for (let m = 0; m < k; m++) {
            const v = vectors[m], phi = new Float64Array(this.nDofs), sc = 1 / Math.sqrt(values[m]);
            for (let s = 0; s < S; s++) for (let d = 0; d < this.nDofs; d++) phi[d] += v[s] * snaps[s].u[d] * sc;
            this.Phi.push(phi);
        }
        this.podEnergy = values.slice(0, k).reduce((a, b) => a + b, 0) / values.reduce((a, b) => a + b, 0);
        // 3. ECSW: rows (snapshot s, mode i), columns elements; each snapshot's rows scaled to unit norm
        const rows = S * k, G = Array.from({ length: rows }, () => new Float64Array(this.nElements)), b = new Float64Array(rows);
        snaps.forEach((sn, s) => {
            this._mu = sn.mu; this._r = sn.r;
            for (let e = 0; e < this.nElements; e++) {
                const Ke = this._elementStiffness(e), dofs = this._elementDofs(e), nd = dofs.length;
                const fe = new Float64Array(nd);
                for (let a = 0; a < nd; a++) { let t = 0; for (let c = 0; c < nd; c++) t += Ke[a * nd + c] * sn.u[dofs[c]]; fe[a] = t; }
                for (let i = 0; i < k; i++) { let t = 0; for (let a = 0; a < nd; a++) t += this.Phi[i][dofs[a]] * fe[a]; G[s * k + i][e] = t; }
            }
            let nrm = 0;
            for (let i = 0; i < k; i++) { b[s * k + i] = G[s * k + i].reduce((x, y) => x + y, 0); nrm += b[s * k + i] ** 2; }
            nrm = Math.sqrt(nrm) || 1;
            for (let i = 0; i < k; i++) { b[s * k + i] /= nrm; for (let e = 0; e < this.nElements; e++) G[s * k + i][e] /= nrm; }
        });
        const w = Solver3D._nnls(G, b, this.ecswTolerance);
        this.ecswWeights = w;
        this.ecswElements = [];
        for (let e = 0; e < this.nElements; e++) if (w[e] > 0) this.ecswElements.push(e);
        this._mu = mu0; this._r = r0;
        console.log(`[Solver3D] trained: ${S} snapshots, k = ${k} (energy ${(100 * this.podEnergy).toFixed(4)}%), ECSW ${this.ecswElements.length} / ${this.nElements} elements`);
    }

    // ── results ────────────────────────────────────────────────────────────────────────────────────────
    /** Displacement and von Mises stress at parametric point (s, t, v) ∈ [0, 1]³ of the current solution. */
    fieldAt(s, t, v) {
        const { p, q, r, knotU, knotV, knotW } = this.patch;
        const a = Solver3D.basis1D(Math.min(Math.max(s, 0), 1), p, knotU), b = Solver3D.basis1D(Math.min(Math.max(t, 0), 1), q, knotV), c = Solver3D.basis1D(Math.min(Math.max(v, 0), 1), r, knotW);
        const { R, G } = this._pointKinematics(a.N, a.dN, b.N, b.dN, c.N, c.dN, a.span, b.span, c.span);
        const u = [0, 0, 0], gradU = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
        let n = 0;
        for (let ia = 0; ia <= p; ia++) for (let ib = 0; ib <= q; ib++) for (let ic = 0; ic <= r; ic++, n++) {
            const base = this._dof(a.span - p + ia, b.span - q + ib, c.span - r + ic, 0);
            for (let m = 0; m < 3; m++) {
                const um = this.uFull[base + m];
                u[m] += R[n] * um;
                for (let l = 0; l < 3; l++) gradU[m][l] += G[3 * n + l] * um;
            }
        }
        const { lam, mu } = this._lame(), eps = [0, 1, 2].map(i => [0, 1, 2].map(j => 0.5 * (gradU[i][j] + gradU[j][i])));
        const tr = eps[0][0] + eps[1][1] + eps[2][2], sig = eps.map((row, i) => row.map((x, j) => 2 * mu * x + (i === j ? lam * tr : 0)));
        const vm = Math.sqrt(0.5 * ((sig[0][0] - sig[1][1]) ** 2 + (sig[1][1] - sig[2][2]) ** 2 + (sig[2][2] - sig[0][0]) ** 2) + 3 * (sig[0][1] ** 2 + sig[1][2] ** 2 + sig[0][2] ** 2));
        return { u, vonMises: vm };
    }

    /**
     * Point of the domain at parametric (s, t, v): the reference patch point X, and the physical point
     * (X through the notch map when this is the 6a model).
     */
    geometryAt(s, t, v) {
        const { p, q, r, knotU, knotV, knotW } = this.patch, { H } = this._dims();
        const cl = (x) => Math.min(Math.max(x, 0), 1);
        const a = Solver3D.basis1D(cl(s), p, knotU), b = Solver3D.basis1D(cl(t), q, knotV), c = Solver3D.basis1D(cl(v), r, knotW);
        const { X } = this._pointKinematicsWithJ(a, b, c);
        let x = X;
        if (this.notch && this._r > 0) { const m = this.evaluatePullbackMapping(X[0], X[1] - H / 2, X[2]); x = [m.x, m.y + H / 2, m.z]; }
        return { reference: X, physical: x };
    }

    /** von Mises stress on the control-point grid (parametric i/(nU−1), …); updates peakStress. */
    computeStresses() {
        const { nU, nV, nW } = this.patch;
        let peak = 0, umax = 0;
        for (let i = 0; i < nU; i++) for (let j = 0; j < nV; j++) for (let k = 0; k < nW; k++) {
            const fd = this.fieldAt(i / (nU - 1), j / (nV - 1), k / (nW - 1));
            this.stresses[(i * nV + j) * nW + k] = fd.vonMises;
            peak = Math.max(peak, fd.vonMises);
            umax = Math.max(umax, Math.hypot(...fd.u));
        }
        this.peakStress = peak;
        this.maxDisplacement = umax;
        if (typeof document !== 'undefined') { const el = document.getElementById('lbl-max-stress'); if (el) el.textContent = peak.toFixed(1); }
        return peak;
    }

    solve() {
        const tStart = Date.now();
        if (!this.Phi || this.Phi.length !== Math.min(this.podModes, this._trainingCases().length)) this.trainECSW();
        const t0 = Date.now();
        if (this.solverMode === 'fom') this.solveFOM();
        else if (this.solverMode === 'rom') this.solveROM();
        else this.solveHyperECSW();
        const tSolve = Date.now() - t0;
        const peak = this.computeStresses();
        return {
            solveTimeMs: tSolve,
            totalTimeMs: Date.now() - tStart,
            fomTimeMs: this.fomTimeMs,
            speedup: this.solverMode === 'fom' ? 1 : (this.fomTimeMs || 0) / Math.max(tSolve, 1),
            nDofs: this.nDofs,
            nElements: this.nElements,
            activeEcswElements: this.ecswElements.length,
            peakStress: peak,
        };
    }

    /** Gauss–Legendre points and weights on [−1, 1] (Newton on P_n). */
    static gaussLegendre(n) {
        const pts = [], wts = [];
        for (let i = 0; i < n; i++) {
            let x = Math.cos(Math.PI * (i + 0.75) / (n + 0.5)), dp = 0;
            for (let it = 0; it < 100; it++) {
                let p0 = 1, p1 = x;
                for (let k = 2; k <= n; k++) { const p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
                const pn = n === 0 ? 1 : (n === 1 ? x : p1), pm = n === 1 ? 1 : p0;
                dp = n * (x * pn - pm) / (x * x - 1);
                const dx = pn / dp; x -= dx;
                if (Math.abs(dx) < 1e-15) break;
            }
            pts.push(x); wts.push(2 / ((1 - x * x) * dp * dp));
        }
        return { pts, wts };
    }

    // ── small dense helpers ────────────────────────────────────────────────────────────────────────────
    static _solveDense(A, b) {
        const n = b.length, M = A.map((r, i) => [...r, b[i]]);
        for (let c = 0; c < n; c++) {
            let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
            [M[c], M[p]] = [M[p], M[c]];
            for (let r = c + 1; r < n; r++) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
        }
        const x = new Array(n).fill(0);
        for (let r = n - 1; r >= 0; r--) { let s = M[r][n]; for (let k = r + 1; k < n; k++) s -= M[r][k] * x[k]; x[r] = s / M[r][r]; }
        return x;
    }

    /** Symmetric eigen-decomposition (cyclic Jacobi), eigenpairs sorted by decreasing value. */
    static _symEig(A0) {
        const n = A0.length, A = A0.map(r => Float64Array.from(r)), V = Array.from({ length: n }, (_, i) => Float64Array.from({ length: n }, (_, j) => +(i === j)));
        for (let sweep = 0; sweep < 100; sweep++) {
            let off = 0;
            for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] ** 2;
            if (off < 1e-30 * (1 + A.reduce((s, r, i) => s + r[i] ** 2, 0))) break;
            for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
                if (Math.abs(A[p][q]) < 1e-300) continue;
                const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
                for (let k = 0; k < n; k++) { const akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; }
                for (let k = 0; k < n; k++) { const apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
                for (let k = 0; k < n; k++) { const vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; }
            }
        }
        const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => A[b][b] - A[a][a]);
        return { values: order.map(i => Math.max(A[i][i], 0)), vectors: order.map(i => Array.from({ length: n }, (_, k) => V[k][i])) };
    }

    /**
     * Lawson–Hanson NNLS: min ‖G w − b‖ with w ≥ 0, stopped as soon as ‖G w − b‖ ≤ tol ‖b‖
     * (the usual ECSW criterion, which keeps the active set small).
     */
    static _nnls(G, b, tol) {
        const m = G.length, n = G[0].length, w = new Float64Array(n), P = new Uint8Array(n), bn = Math.hypot(...b) || 1;
        const resid = () => { const r = Float64Array.from(b); for (let i = 0; i < m; i++) for (let j = 0; j < n; j++) if (w[j]) r[i] -= G[i][j] * w[j]; return r; };
        const lsq = (idx) => {   // least squares on the passive columns (normal equations, small)
            const A = idx.map(a => idx.map(c => { let s = 0; for (let i = 0; i < m; i++) s += G[i][a] * G[i][c]; return s; }));
            const rhs = idx.map(a => { let s = 0; for (let i = 0; i < m; i++) s += G[i][a] * b[i]; return s; });
            const scale = Math.max(...A.map((r, i) => r[i]), 1e-300);
            A.forEach((r, i) => { r[i] += 1e-12 * scale; });
            return Solver3D._solveDense(A, rhs);
        };
        for (let outer = 0; outer < 3 * n; outer++) {
            const r = resid();
            if (Math.hypot(...r) <= tol * bn) break;
            let best = -1, bestVal = 0;
            for (let j = 0; j < n; j++) if (!P[j]) { let g = 0; for (let i = 0; i < m; i++) g += G[i][j] * r[i]; if (g > bestVal) { bestVal = g; best = j; } }
            if (best < 0) break;
            P[best] = 1;
            for (let inner = 0; inner < 3 * n; inner++) {
                const idx = []; for (let j = 0; j < n; j++) if (P[j]) idx.push(j);
                const z = lsq(idx);
                if (z.every(v => v > 0)) { idx.forEach((j, a) => { w[j] = z[a]; }); break; }
                let alpha = Infinity;
                idx.forEach((j, a) => { if (z[a] <= 0) alpha = Math.min(alpha, w[j] / (w[j] - z[a])); });
                idx.forEach((j, a) => { w[j] += alpha * (z[a] - w[j]); if (w[j] <= 1e-14) { w[j] = 0; P[j] = 0; } });
            }
        }
        return w;
    }
}

if (typeof window !== 'undefined') window.Solver3D = Solver3D;
if (typeof module !== 'undefined' && module.exports) module.exports = { Solver3D };
