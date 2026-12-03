/**
 * Phase 3.3 physics: twisted / torqued annulus (Ri = 2, Ro = 4) with the shared IGANonlinearSolver.
 * DOM-free so it can be validated headless (see .claude/skills/iga-rom-validation).
 *
 * Units: N, mm, MPa (E = 1e5 MPa), thickness 1 mm, so torques are in N·mm.
 *
 *  - Inner edge (row j = 0) is clamped; the load acts on the outer edge (row j = nV - 1, i.e. r = Ro).
 *  - Twist mode: the outer edge is rotated rigidly by θ, ramped in angle over the load steps.
 *  - Torque mode: a tangential follower traction τ = M / (2π Ro²) per unit reference length on the outer
 *    edge (work-equivalent nodal forces), re-evaluated inside every Newton iteration, so the total torque
 *    about the centre is M in the reference configuration.
 *  - Reported: reaction torque on the clamped edge, outer-edge rotation, max Green–Lagrange strain and
 *    min det F (det F <= 0 means the material has inverted).
 */
class Lab33Physics {
    constructor(engine, solver) {
        this.engine = engine;
        this.solver = solver;
        this.solver._debugMath = false;   // per-Gauss-point logging would flood the console
        this.Ri = 2.0;
        this.Ro = 4.0;
        this.patch = NURBSPresets.generateAnnulus(this.Ri, this.Ro);
        RefineUtils.apply(this.engine, this.patch, { p: 3, h: 1 });
        this.nU = this.patch.controlPoints.length;
        this.nV = this.patch.controlPoints[0].length;
        this.jOut = this.nV - 1;
        this.iterations = 25;
        this._edgeQuad = this._buildEdgeQuadrature();
    }

    dof(i, j) { return (i * this.nV + j) * 2; }

    // Absolute Newton tolerance on the residual norm. The 1e11 boundary penalty puts a round-off floor near
    // 1e-5, so 1e-6 (the solver default) can never be met; 1e-9 of the load scale (N) is plenty.
    toleranceFor(forceScale) { return Math.max(1e-4, 1e-9 * forceScale); }

    // ── Boundary conditions ──────────────────────────────────────────────
    clampedBCs() {
        const bcs = [];
        for (let i = 0; i < this.nU; i++) bcs.push({ i, j: 0, axis: 'both', value: 0 });
        return bcs;
    }

    twistBCs(thetaDeg) {
        const bcs = this.clampedBCs();
        const t = thetaDeg * Math.PI / 180, c = Math.cos(t), s = Math.sin(t);
        for (let i = 0; i < this.nU; i++) {
            const cp = this.patch.controlPoints[i][this.jOut];
            bcs.push({ i, j: this.jOut, axis: 'x', value: c * cp.x - s * cp.y - cp.x });
            bcs.push({ i, j: this.jOut, axis: 'y', value: s * cp.x + c * cp.y - cp.y });
        }
        return bcs;
    }

    // ── Outer-edge follower traction ─────────────────────────────────────
    _edgeBasis(xi) {
        const { p, U, weights } = this.patch;
        const R = new Float64Array(this.nU);
        let W = 0;
        for (let i = 0; i < this.nU; i++) {
            const N = this.engine.basis1D(i, p, U, xi);
            R[i] = N * weights[i][this.jOut];
            W += R[i];
        }
        for (let i = 0; i < this.nU; i++) R[i] /= W;
        return R;
    }

    _buildEdgeQuadrature() {
        const { p, U } = this.patch;
        const knots = [...new Set(U)];
        const g = [-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640];
        const gw = [0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891];
        const pts = [];
        const h = 1e-7;
        const X = (xi) => {
            const R = this._edgeBasis(Math.min(Math.max(xi, 0), 1 - 1e-12));
            let x = 0, y = 0;
            for (let i = 0; i < this.nU; i++) { const cp = this.patch.controlPoints[i][this.jOut]; x += R[i] * cp.x; y += R[i] * cp.y; }
            return { x, y };
        };
        for (let k = 0; k < knots.length - 1; k++) {
            const a = knots[k], b = knots[k + 1];
            if (b - a < 1e-12) continue;
            for (let q = 0; q < g.length; q++) {
                const xi = 0.5 * (b - a) * g[q] + 0.5 * (a + b);
                const w = 0.5 * (b - a) * gw[q];
                const R = this._edgeBasis(xi);
                const dR = new Float64Array(this.nU);
                const Rp = this._edgeBasis(Math.min(xi + h, 1 - 1e-12)), Rm = this._edgeBasis(Math.max(xi - h, 0));
                for (let i = 0; i < this.nU; i++) dR[i] = (Rp[i] - Rm[i]) / (2 * h);
                const p1 = X(xi + h), p0 = X(xi - h);
                const dsdxi = Math.hypot(p1.x - p0.x, p1.y - p0.y) / (2 * h);
                pts.push({ R, dR, w: w * dsdxi });   // w includes the reference arc-length Jacobian
            }
        }
        return pts;
    }

    // Work-equivalent nodal forces of a tangential traction of magnitude τ = M/(2π Ro²) per unit reference
    // length, pointing counter-clockwise along the CURRENT outer edge (a follower load).
    followerForces(u, M) {
        const F = new Float64Array(this.nU * this.nV * 2);
        const tau = M / (2 * Math.PI * this.Ro * this.Ro) * this.solver.thickness;
        const cps = this.patch.controlPoints;
        for (const qp of this._edgeQuad) {
            // current position and tangent of the outer edge
            let x = 0, y = 0, tx = 0, ty = 0;
            for (let i = 0; i < this.nU; i++) {
                const d = this.dof(i, this.jOut);
                const px = cps[i][this.jOut].x + u[d], py = cps[i][this.jOut].y + u[d + 1];
                x += qp.R[i] * px; y += qp.R[i] * py;
                tx += qp.dR[i] * px; ty += qp.dR[i] * py;
            }
            const tn = Math.hypot(tx, ty);
            if (tn < 1e-14) continue;
            tx /= tn; ty /= tn;
            if (x * ty - y * tx < 0) { tx = -tx; ty = -ty; }   // make it counter-clockwise
            for (let i = 0; i < this.nU; i++) {
                const f = qp.R[i] * tau * qp.w;
                const d = this.dof(i, this.jOut);
                F[d] += f * tx; F[d + 1] += f * ty;
            }
        }
        return F;
    }

    // ── Solves ───────────────────────────────────────────────────────────
    solveTwist(thetaDeg, steps) {
        let u = new Float64Array(this.nU * this.nV * 2);
        const history = [];
        const tol = this.toleranceFor(this.solver.E * this.Ri * Math.max(Math.abs(thetaDeg), 1) * Math.PI / 180);
        let converged = true;
        for (let s = 1; s <= steps; s++) {
            const res = this.solver.solveNonlinear(this.patch, this.twistBCs(thetaDeg * s / steps), [],
                { iterations: this.iterations, tolerance: tol, steps: 1, initialU: u });
            res.residualHistory.forEach(h => history.push({ step: s, iter: h.iter, norm: h.norm }));
            u = res.u;
            const last = res.residualHistory[res.residualHistory.length - 1];
            if (res.diverged || !last || !(last.norm < tol)) { converged = false; if (res.diverged) break; }
        }
        return { u, residualHistory: history, converged, tolerance: tol };
    }

    solveTorque(M, steps) {
        const tol = this.toleranceFor(Math.abs(M) / this.Ro);
        const res = this.solver.solveNonlinear(this.patch, this.clampedBCs(), [], {
            iterations: this.iterations, tolerance: tol, steps,
            updateLoad: (u, fraction) => this.followerForces(u, M * fraction),
        });
        // converged if every step's last residual reached the tolerance
        const lastPerStep = new Map();
        res.residualHistory.forEach(h => lastPerStep.set(h.step, h.norm));
        let converged = !res.diverged && lastPerStep.size === steps;
        lastPerStep.forEach(n => { if (!(n < tol)) converged = false; });
        return { u: res.u, residualHistory: res.residualHistory, converged, tolerance: tol };
    }

    // ── Post-processing ──────────────────────────────────────────────────
    // Torque transmitted to the clamped inner edge, about the centre (N·mm). Positive = counter-clockwise;
    // in equilibrium it equals the applied torque. (The support's reaction on the ring is F_int at the
    // clamped nodes, so the torque on the support is minus its moment.)
    reactionTorque(u) {
        const F = this.solver.calculateInternalForce(this.patch, u);
        let T = 0;
        for (let i = 0; i < this.nU; i++) {
            const d = this.dof(i, 0), cp = this.patch.controlPoints[i][0];
            T -= cp.x * F[d + 1] - cp.y * F[d];
        }
        return T;
    }

    // Mean rigid rotation of the outer edge control points (degrees, counter-clockwise positive).
    outerRotationDeg(u) {
        let sum = 0, n = 0;
        for (let i = 0; i < this.nU - 1; i++) {   // last point duplicates the first (closed ring)
            const cp = this.patch.controlPoints[i][this.jOut], d = this.dof(i, this.jOut);
            const a0 = Math.atan2(cp.y, cp.x), a1 = Math.atan2(cp.y + u[d + 1], cp.x + u[d]);
            let da = a1 - a0;
            while (da > Math.PI) da -= 2 * Math.PI;
            while (da < -Math.PI) da += 2 * Math.PI;
            sum += da; n++;
        }
        return sum / n * 180 / Math.PI;
    }

    // Green–Lagrange strain, 2nd Piola–Kirchhoff stress (solver's material law) and det F at (ξ, η).
    fieldAt(u, xi, eta) {
        const deriv = this.engine.getSurfaceDerivatives(this.patch, xi, eta);
        const { grads, activeIndices } = this.solver.getBParametric(this.patch, xi, eta, deriv);
        let ux = 0, uy = 0, vx = 0, vy = 0;
        for (const k of activeIndices) {
            const [gx, gy] = grads[k];
            ux += gx * u[2 * k]; uy += gy * u[2 * k];
            vx += gx * u[2 * k + 1]; vy += gy * u[2 * k + 1];
        }
        const Exx = ux + 0.5 * (ux * ux + vx * vx);
        const Eyy = vy + 0.5 * (uy * uy + vy * vy);
        const Exy = 0.5 * ((uy + vx) + (ux * uy + vx * vy));
        const detF = (1 + ux) * (1 + vy) - uy * vx;
        const s = this.solver;
        const D = s.analysisType === 'plane-strain' ? s.getPlaneStrainD() : s.getPlaneStressD();
        const Sxx = D[0][0] * Exx + D[0][1] * Eyy, Syy = D[1][0] * Exx + D[1][1] * Eyy, Sxy = D[2][2] * 2 * Exy;
        const Szz = s.analysisType === 'plane-strain' ? s.nu * (Sxx + Syy) : 0;
        const vonMises = Math.sqrt(0.5 * ((Sxx - Syy) ** 2 + (Syy - Szz) ** 2 + (Szz - Sxx) ** 2) + 3 * Sxy * Sxy);
        // largest principal Green–Lagrange strain magnitude
        const m = 0.5 * (Exx + Eyy), rr = Math.hypot(0.5 * (Exx - Eyy), Exy);
        const maxStrain = Math.max(Math.abs(m + rr), Math.abs(m - rr));
        return { Exx, Eyy, Exy, detF, vonMises, maxStrain };
    }

    strainSummary(u, res = 24) {
        let maxStrain = 0, minDetF = Infinity;
        for (let a = 0; a <= res; a++) {
            for (let b = 0; b <= res; b++) {
                const f = this.fieldAt(u, Math.min(a / res, 1 - 1e-9), Math.min(b / res, 1 - 1e-9));
                if (isFinite(f.maxStrain)) maxStrain = Math.max(maxStrain, f.maxStrain);
                if (isFinite(f.detF)) minDetF = Math.min(minDetF, f.detF);
            }
        }
        return { maxStrain, minDetF };
    }

    // Linear-elastic reference: torque needed to rotate the outer edge by θ (plane strain, clamped inner edge).
    // φ = T/(4π μ t) (1/Ri² − 1/Ro²)  →  T = 4π μ t φ / (1/Ri² − 1/Ro²)
    analyticTorque(thetaDeg) {
        const mu = this.solver.E / (2 * (1 + this.solver.nu));
        return 4 * Math.PI * mu * this.solver.thickness * (thetaDeg * Math.PI / 180) / (1 / this.Ri ** 2 - 1 / this.Ro ** 2);
    }
}

if (typeof window !== 'undefined') window.Lab33Physics = Lab33Physics;
