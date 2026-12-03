/**
 * DEIM Engine — Online Solver & Reconstruction Component
 */

/**
 * ONLINE: DEIM Force Reconstruction (from sampled entries only)
 */
DEIMEngine.prototype.reconstruct = function (F_partial) {
    const m = this.m;
    const N = this.U_f.rows;

    // Solve (P^T U_f) c = F_partial
    const PtU_copy = this.PtU.map(row => new Float64Array(row));
    const c = DEIMEngine._solveLinear(PtU_copy, Array.from(F_partial));

    // Reconstruct: F̃ = U_f · c
    const result = new Float64Array(N);
    for (let i = 0; i < N; i++) {
        let sum = 0;
        for (let j = 0; j < m; j++) sum += this.U_f.get(i, j) * c[j];
        result[i] = sum;
    }
    return result;
};

/**
 * ONLINE: DEIM-Accelerated Newton-Raphson Solver
 */
DEIMEngine.prototype.solveReduced = function (fomSolver, romEngine, patch, bcs, loads, options = {}) {
    const { iterations = 15, tolerance = 1e-6, steps = 1 } = options;
    const Phi = romEngine.Phi;
    if (!Phi) throw new Error('POD basis not computed');
    if (!this.indices) throw new Error('DEIM not trained');

    const { Matrix } = window.mlMatrix;
    const k = Phi.columns;
    const nDofs = Phi.rows;
    const nV = patch.controlPoints[0].length;

    let ur = new Float64Array(k);
    const residualHistory = [];

    // Build full external force vector
    const F_ext_total = new Float64Array(nDofs);
    loads.forEach(l => {
        const idx = (l.i * nV + l.j) * 2;
        F_ext_total[idx] += l.fx;
        F_ext_total[idx + 1] += l.fy;
    });

    // Pre-compute projected external force: Φ^T F_ext
    const PhiT = Phi.transpose();
    const F_ext_red_total = new Float64Array(k);
    for (let i = 0; i < k; i++) {
        let dot = 0;
        for (let d = 0; d < nDofs; d++) dot += PhiT.get(i, d) * F_ext_total[d];
        F_ext_red_total[i] = dot;
    }

    // Pre-compute M_deim = Φ^T U_f (P^T U_f)^-1 [k × m] for ultra-fast direct projection
    const M_deim = Array.from({ length: k }, () => new Float64Array(this.m));
    for (let i = 0; i < k; i++) {
        for (let j = 0; j < this.m; j++) {
            let sum = 0;
            for (let l = 0; l < this.kf; l++) {
                let val_PhiT_Uf = 0;
                for (let d = 0; d < nDofs; d++) val_PhiT_Uf += PhiT.get(i, d) * this.U_f.get(d, l);
                sum += val_PhiT_Uf * this.PtU_pinv[l][j];
            }
            M_deim[i][j] = sum;
        }
    }

    for (let s = 1; s <= steps; s++) {
        const loadFraction = s / steps;

        for (let iter = 0; iter < iterations; iter++) {
            // 1. Expand to full space
            const u_full = new Float64Array(nDofs);
            for (let d = 0; d < nDofs; d++) {
                for (let j = 0; j < k; j++) u_full[d] += Phi.get(d, j) * ur[j];
            }

            // 2. Tangent consistent with the DEIM residual below: d(f_red)/d(ur) = M_deim · K[P, :] · Φ (+ Kp_red).
            // The projected full tangent Φᵀ K Φ is not the derivative of that residual, so Newton with it
            // converged only linearly (about 6% per iteration) and stopped well short of the DEIM solution.
            const Kt_full = fomSolver.calculateTangentStiffness(patch, u_full);
            const Kt_red = this._consistentTangent(Kt_full, Phi, M_deim, k);

            // 2. Compute F_int using the specialized HYPER-REDUCED assembly.
            // This is O(m) instead of O(N).
            const F_partial = this.calculateSampledInternalForce(fomSolver, patch, u_full);

            // 3. Compute reduced internal force directly: f_red = M_deim * F_partial
            const f_red = new Float64Array(k);
            for (let i = 0; i < k; i++) {
                for (let j = 0; j < this.m; j++) {
                    f_red[i] += M_deim[i][j] * F_partial[j];
                }
            }

            // 4. Compute reduced residual: R_r = Φ^T F_ext - f_red - Φ^T F_penalty
            const R_red = new Float64Array(k);
            for (let i = 0; i < k; i++) {
                // Restore exact penalty contribution (pushes against the wall)
                let penalty_proj = 0;
                if (this.Kp_red) {
                    for (let j = 0; j < k; j++) penalty_proj += this.Kp_red[i][j] * ur[j];
                }
                R_red[i] = F_ext_red_total[i] * loadFraction - f_red[i] - penalty_proj;
            }

            // 5. Check convergence
            let resNorm = 0;
            for (let i = 0; i < k; i++) resNorm += R_red[i] * R_red[i];
            const norm = Math.sqrt(resNorm);
            residualHistory.push({ step: s, iter, norm });

            if (isNaN(norm) || norm > 1e12) {
                console.error(`DEIM Solver Diverged at Step ${s}, Iter ${iter} | Norm: ${norm.toExponential(3)}`);
                return { u: null, ur, residualHistory, diverged: true };
            }

            if (norm < tolerance && iter > 0) break;

            // 6. Reduced system solve (using step-wise tangent Kt_red)
            const dur = fomSolver.gaussianElimination(Kt_red, Array.from(R_red));
            for (let i = 0; i < k; i++) ur[i] += dur[i];
        }
    }

    // Reconstruct full displacement
    const u = new Float64Array(nDofs);
    for (let d = 0; d < nDofs; d++) {
        let sum = 0;
        for (let j = 0; j < k; j++) sum += Phi.get(d, j) * ur[j];
        u[d] = sum;
    }

    return {
        u,
        ur,
        residualHistory,
        sampledCount: this.m,
        totalDofs: nDofs
    };
};

/**
 * Jacobian of the DEIM reduced residual with respect to ur: M_deim · K[P, :] · Φ, plus the exact projected
 * penalty Kp_red when the residual uses it. Rows of constrained DOFs are zero, as in the sampled force.
 */
DEIMEngine.prototype._consistentTangent = function (Kt_full, Phi, M_deim, k) {
    const nDofs = Phi.rows;
    const constrained = new Set((this.constrainedDofs || []).map(Number));
    const KsPhi = [];   // m × k: sampled tangent rows times Φ
    for (let j = 0; j < this.m; j++) {
        const row = new Float64Array(k), dof = this.indices[j];
        if (!constrained.has(dof)) {
            const K = Kt_full[dof];
            for (let d = 0; d < nDofs; d++) {
                const kd = K[d];
                if (kd !== 0) for (let c = 0; c < k; c++) row[c] += kd * Phi.get(d, c);
            }
        }
        KsPhi.push(row);
    }
    const J = Array.from({ length: k }, () => new Array(k).fill(0));
    for (let i = 0; i < k; i++) {
        for (let j = 0; j < this.m; j++) {
            const mij = M_deim[i][j];
            if (mij !== 0) for (let c = 0; c < k; c++) J[i][c] += mij * KsPhi[j][c];
        }
        if (this.Kp_red) for (let c = 0; c < k; c++) J[i][c] += this.Kp_red[i][c];
    }
    return J;
};

/**
 * Specialized assembly that ONLY computes the values at DEIM indices.
 * This is the core of the speedup.
 */
DEIMEngine.prototype.calculateSampledInternalForce = function (fomSolver, patch, u_disp) {
    // Reset only active DOFs in the buffer (O(m) instead of O(N))
    this.activeDofs.forEach(d => this._fBuf[d] = 0);

    const { p, q } = patch;
    const gRule = window.GaussQuadrature2D.getPoints(Math.max(patch.p, patch.q) + 1);

    // CRITICAL: Reset ONLY the active DOFs in the buffer to ensure O(m) performance
    if (this.activeDofs) {
        for (let i = 0; i < this.activeDofs.length; i++) this._fBuf[this.activeDofs[i]] = 0;
    }

    this.activeElements.forEach(el => {
        const { uMin, uMax, vMin, vMax } = el;
        for (let gu = 0; gu < gRule.points.length; gu++) {
            const u = ((uMax - uMin) * gRule.points[gu] + (uMax + uMin)) / 2;
            const wu = gRule.weights[gu] * (uMax - uMin) / 2;
            for (let gv = 0; gv < gRule.points.length; gv++) {
                const v = ((vMax - vMin) * gRule.points[gv] + (vMax + vMin)) / 2;
                const wv = gRule.weights[gv] * (vMax - vMin) / 2;

                const deriv = fomSolver.engine.getSurfaceDerivatives(patch, u, v);
                const { grads: B_param, detJ, activeIndices } = fomSolver.getBParametric(patch, u, v, deriv);

                let dudx = 0, dudy = 0, dvdx = 0, dvdy = 0;
                for (let a = 0; a < activeIndices.length; a++) {
                    const k = activeIndices[a];
                    dudx += B_param[k][0] * u_disp[k * 2];
                    dudy += B_param[k][1] * u_disp[k * 2];
                    dvdx += B_param[k][0] * u_disp[k * 2 + 1];
                    dvdy += B_param[k][1] * u_disp[k * 2 + 1];
                }

                const Exx = dudx + 0.5 * (dudx * dudx + dvdx * dvdx);
                const Eyy = dvdy + 0.5 * (dudy * dudy + dvdy * dvdy);
                const Exy2 = (dudy + dvdx) + (dudx * dudy + dvdx * dvdy);

                const D = fomSolver.getD();
                const Sxx = D[0][0] * Exx + D[0][1] * Eyy;
                const Syy = D[1][0] * Exx + D[1][1] * Eyy;
                const Sxy = D[2][2] * Exy2;

                const factor = detJ * wu * wv * fomSolver.thickness;

                for (let a = 0; a < activeIndices.length; a++) {
                    const k = activeIndices[a];
                    const dRdx = B_param[k][0], dRdy = B_param[k][1];

                    const bexx_u = (1 + dudx) * dRdx;
                    const bexx_v = (dvdx) * dRdx;
                    const beyy_u = (dudy) * dRdy;
                    const beyy_v = (1 + dvdy) * dRdy;
                    const bexy_u = (1 + dudx) * dRdy + dudy * dRdx;
                    const bexy_v = (1 + dvdy) * dRdx + dvdx * dRdy;

                    this._fBuf[k * 2] += (bexx_u * Sxx + beyy_u * Syy + bexy_u * Sxy) * factor;
                    this._fBuf[k * 2 + 1] += (bexx_v * Sxx + beyy_v * Syy + bexy_v * Sxy) * factor;
                }
            }
        }
    });

    // Apply Mask: Zero out constrained DOFs (reactions) to match training basis
    if (this.constrainedDofs) {
        this.constrainedDofs.forEach(d => this._fBuf[d] = 0);
    }

    // Extract ONLY the DEIM indices
    const F_partial = new Float64Array(this.m);
    for (let i = 0; i < this.m; i++) {
        F_partial[i] = this._fBuf[this.indices[i]];
    }
    return F_partial;
};

/**
 * Reconstructs the full N-dimensional force vector from the sampled M-dimensional vector.
 * F_full = U_f * (P^T U_f)^-1 * F_sampled
 */
DEIMEngine.prototype.reconstructFullForce = function (f_sampled) {
    const N = this.U_f.rows;
    const kf = this.kf;
    const m = this.m;

    // 1. Solve for interpolation coefficients: c = (P^T U_f)^-1 * F_sampled
    const c = new Float64Array(kf);
    for (let i = 0; i < kf; i++) {
        for (let j = 0; j < m; j++) {
            c[i] += this.PtU_pinv[i][j] * f_sampled[j];
        }
    }

    // 2. Expand back to full space: F_full = U_f * c
    const F_full = new Float64Array(N);
    for (let i = 0; i < N; i++) {
        for (let j = 0; j < kf; j++) {
            F_full[i] += this.U_f.get(i, j) * c[j];
        }
    }
    return F_full;
};
