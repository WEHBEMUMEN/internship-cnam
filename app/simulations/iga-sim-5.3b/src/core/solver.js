/**
 * Phase 5.3b - Reference Configuration Mapping Solver with ECSW Hyper-reduction (Non-Linear)
 * Parallel physical (Naive) and pullback (Mapped) non-linear elastic structural dynamics,
 * with optional Energy-Conserving Sampling and Weighting (ECSW) hyper-reduction on a POD Reduced Basis.
 */

class MappingSolver {
    constructor(engine) {
        this.engine = engine;
        this.E = 200000;      // Young's Modulus (MPa)
        this.nu = 0.3;        // Poisson's Ratio
        this.thickness = 1.0;
        this.rho = 1.0;       // Damping/Mass density scaler

        // Cantilever Beam dimensions
        this.L = 10.0;
        this.H = 2.0;

        // Shape parameter limits
        this._mu = 5.0;        // Notch center
        this._r = 0.3;         // Notch depth
        this.sigma = 0.6;     // Notch width factor

        // State trackers
        this.referencePatch = null;
        this.precomputedGauss = null;

        // Dynamic Solver Parameters
        this.dt = 0.05;
        this.time = 0.0;
        this.alphaM = 0.08;   // Rayleigh mass damping
        this.betaK = 0.003;   // Rayleigh stiffness damping
        
        // Dynamic States (Full Order Model)
        this.uNaive = null;
        this.vNaive = null;
        this.aNaive = null;
        this.uMapped = null;
        this.vMapped = null;
        this.aMapped = null;

        // Reduced Order Model (ROM) States for ECSW
        this.useECSW = false;
        this.mappedSolverType = 'ECSW'; // 'FOM' | 'Galerkin' | 'ECSW'
        this.ecswElements = [];
        this.ecswWeights = [];
        this.Phi = null;       // POD reduced basis (rows = modes)
        this.romModes = 4;             // number of POD modes kept
        this.romTrainingLevels = 4;    // load levels per direction in the training sweep
        this.romTrainingMaxAmp = 300;  // largest training load = top of the force-amplitude slider
        this.ecswTolerance = 1e-4;     // relative force-fit tolerance for the NNLS element selection
        this.podEnergy = null;
        this.ecswFitError = null;
        
        // Reduced coordinate states
        this.qMapped = null;   // Reduced displacement coordinates [q1, q2]
        this.dqMapped = null;  // Reduced velocity coordinates
        this.d2qMapped = null; // Reduced acceleration coordinates

        // External Force
        this.forceAmp = 150.0;
        this.forceFreq = 1.2;
        
        // Verifier step tracker
        this.stepCount = 0;
    }

    get mu() {
        return this._mu;
    }
    set mu(val) {
        if (this._mu === val) return;
        this._mu = val;
        this.handleGeometryParameterChange();
    }

    get r() {
        return this._r;
    }
    set r(val) {
        if (this._r === val) return;
        this._r = val;
        this.handleGeometryParameterChange();
    }

    handleGeometryParameterChange() {
        if (!this.referencePatch) return; // Not initialized yet

        const hasExistingBasis = (this.Phi && this.Phi.length > 0);
        const nDofs = this.referencePatch.controlPoints.length * this.referencePatch.controlPoints[0].length * 2;
        
        // Temporarily store physical states to project them
        let uTemp = null, vTemp = null, aTemp = null;
        if (hasExistingBasis && this.uMapped) {
            uTemp = new Float64Array(this.uMapped);
            vTemp = new Float64Array(this.vMapped);
            aTemp = new Float64Array(this.aMapped);
        }

        // Re-train ECSW and recompute basis Phi and ecswWeights for the new shape parameter state
        this.trainECSW();

        // Project the physical states back into the new coordinate space
        if (hasExistingBasis && uTemp && this.qMapped) {
            const nModes = this.Phi.length;
            this.qMapped.fill(0);
            this.dqMapped.fill(0);
            this.d2qMapped.fill(0);

            for (let m = 0; m < nModes; m++) {
                let q_m = 0, dq_m = 0, d2q_m = 0;
                const phi_m = this.Phi[m];
                for (let i = 0; i < nDofs; i++) {
                    q_m += uTemp[i] * phi_m[i];
                    dq_m += vTemp[i] * phi_m[i];
                    d2q_m += aTemp[i] * phi_m[i];
                }
                this.qMapped[m] = q_m;
                this.dqMapped[m] = dq_m;
                this.d2qMapped[m] = d2q_m;
            }

            // Reconstruct full displacement fields immediately using the new basis and projected coordinates to prevent jump discontinuities
            this.uMapped.fill(0);
            this.vMapped.fill(0);
            this.aMapped.fill(0);
            for (let i = 0; i < nDofs; i++) {
                for (let m = 0; m < nModes; m++) {
                    this.uMapped[i] += this.Phi[m][i] * this.qMapped[m];
                    this.vMapped[i] += this.Phi[m][i] * this.dqMapped[m];
                    this.aMapped[i] += this.Phi[m][i] * this.d2qMapped[m];
                }
            }
        }
    }

    /**
     * Initialize reference patch, precomputed Gauss points, and train ECSW Reduced Basis
     */
    initializeReference(hLevel = 0, pLevel = 0) {
        console.log(`[Solver] Initializing Reference Configuration (h=${hLevel}, p=${pLevel})...`);
        const flatPatch = window.GeometryFactory.generateNotchedBeam(this.L, this.H, this.mu, 0.0);
        this.referencePatch = window.GeometryFactory.refine(flatPatch, hLevel, pLevel);

        const patch = this.referencePatch;
        const { p, q, U, V, weights, controlPoints } = patch;
        const nU = controlPoints.length;
        const nV = controlPoints[0].length;

        // Precompute Gauss quadrature evaluation data grouped by elements
        const uniqueU = [...new Set(U)];
        const uniqueV = [...new Set(V)];
        const gRule = GaussQuadrature2D.getPoints(Math.max(p, q) + 1);

        const list = [];
        let elementIdx = 0;

        for (let i = 0; i < uniqueU.length - 1; i++) {
            const uMin = uniqueU[i], uMax = uniqueU[i+1];
            if (uMax - uMin < 1e-10) continue;

            for (let j = 0; j < uniqueV.length - 1; j++) {
                const vMin = uniqueV[j], vMax = uniqueV[j+1];
                if (vMax - vMin < 1e-10) continue;

                const elementGaussPoints = [];

                for (let gu = 0; gu < gRule.points.length; gu++) {
                    const u = ((uMax - uMin) * gRule.points[gu] + (uMax + uMin)) / 2;
                    const wu = gRule.weights[gu] * (uMax - uMin) / 2;

                    for (let gv = 0; gv < gRule.points.length; gv++) {
                        const v_val = ((vMax - vMin) * gRule.points[gv] + (vMax + vMin)) / 2;
                        const wv = gRule.weights[gv] * (vMax - vMin) / 2;

                        const detJ_ref = this.engine.getJacobianDeterminant(patch, u, v_val);
                        const deriv_ref = this.engine.getSurfaceDerivatives(patch, u, v_val);

                        const hx = deriv_ref.pos.x;
                        const hy = deriv_ref.pos.y;

                        const W = deriv_ref.W, Wu = deriv_ref.Wu, Wv = deriv_ref.Wv;

                        const J = [[deriv_ref.dU.x, deriv_ref.dV.x], [deriv_ref.dU.y, deriv_ref.dV.y]];
                        let detJ_2D = J[0][0] * J[1][1] - J[0][1] * J[1][0];
                        if (Math.abs(detJ_2D) < 1e-12) detJ_2D = (detJ_2D >= 0) ? 1e-12 : -1e-12;
                        const J_inv = [
                            [ J[1][1]/detJ_2D, -J[0][1]/detJ_2D],
                            [-J[1][0]/detJ_2D,  J[0][0]/detJ_2D]
                        ];

                        const spanU = this.engine.findSpan(nU - 1, p, u, U);
                        const spanV = this.engine.findSpan(nV - 1, q, v_val, V);

                        const dersU = this.engine.basisFunsDerivs(spanU, u, p, U, 1);
                        const dersV = this.engine.basisFunsDerivs(spanV, v_val, q, V, 1);

                        const activeNodes = [];
                        for (let iu = 0; iu <= p; iu++) {
                            const cpI = spanU - p + iu;
                            const Ni = dersU[0][iu];
                            const dNi = dersU[1][iu];

                            for (let jv = 0; jv <= q; jv++) {
                                const cpJ = spanV - q + jv;
                                const Mj = dersV[0][jv];
                                const dMj = dersV[1][jv];

                                const w = weights[cpI][cpJ];
                                const dRdu = ((dNi * Mj * w) * W - (Ni * Mj * w) * Wu) / (W * W);
                                const dRdv = ((Ni * dMj * w) * W - (Ni * Mj * w) * Wv) / (W * W);

                                const dRdx = J_inv[0][0] * dRdu + J_inv[1][0] * dRdv;
                                const dRdy = J_inv[0][1] * dRdu + J_inv[1][1] * dRdv;

                                activeNodes.push({
                                    dofIdx: (cpI * nV + cpJ) * 2,
                                    nodeIdx: cpI * nV + cpJ,
                                    dRdx_ref: dRdx,
                                    dRdy_ref: dRdy
                                });
                            }
                        }

                        elementGaussPoints.push({
                            hx, hy,
                            detJ_ref,
                            weightFactor: wu * wv,
                            activeNodes
                        });
                    }
                }

                list.push({
                    elementIdx,
                    gaussPoints: elementGaussPoints
                });
                elementIdx++;
            }
        }

        this.precomputedGauss = list;
        
        // Reset dynamic states
        this.resetDynamicStates();

        // Train ECSW and build POD Basis
        this.trainECSW();
    }

    resetDynamicStates() {
        const nDofs = this.referencePatch.controlPoints.length * this.referencePatch.controlPoints[0].length * 2;
        this.uNaive = new Float64Array(nDofs).fill(0);
        this.vNaive = new Float64Array(nDofs).fill(0);
        this.aNaive = new Float64Array(nDofs).fill(0);

        this.uMapped = new Float64Array(nDofs).fill(0);
        this.vMapped = new Float64Array(nDofs).fill(0);
        this.aMapped = new Float64Array(nDofs).fill(0);

        this.qMapped = new Float64Array(2).fill(0);
        this.dqMapped = new Float64Array(2).fill(0);
        this.d2qMapped = new Float64Array(2).fill(0);

        this.time = 0.0;
    }

    getPlaneStressD() {
        const factor = this.E / (1 - this.nu * this.nu);
        return [
            [factor, factor * this.nu, 0],
            [factor * this.nu, factor, 0],
            [0, 0, factor * (1 - this.nu) / 2]
        ];
    }

    /**
     * Physical non-linear internal forces and tangent stiffness assembly on morphed mesh Ω(μ, r)
     */
    assembleNaiveNonlinearForceAndStiffness(mu, r, u) {
        const morphedPatchBase = window.GeometryFactory.generateNotchedBeam(this.L, this.H, mu, r);
        const nU_ref = this.referencePatch.controlPoints.length;
        const nV_ref = this.referencePatch.controlPoints[0].length;
        
        let refinedPatch = morphedPatchBase;
        const hSteps = Math.round(Math.log2((nU_ref - 3) / 18)); 
        const pSteps = this.referencePatch.p - 2;

        refinedPatch = window.GeometryFactory.refine(morphedPatchBase, Math.max(0, hSteps), Math.max(0, pSteps));

        const solver = new window.IGA2DSolver(this.engine);
        solver.E = this.E;
        solver.nu = this.nu;
        solver.thickness = this.thickness;

        const K = solver.calculateTangentStiffness(refinedPatch, u);
        solver.applyPenaltyConstraints(K, refinedPatch);
        
        const F_int = solver.calculateInternalForce(refinedPatch, u);
        return { K, F_int };
    }

    assembleNaiveStiffness(mu, r) {
        const nDofs = this.referencePatch.controlPoints.length * this.referencePatch.controlPoints[0].length * 2;
        const zeroU = new Float64Array(nDofs);
        return this.assembleNaiveNonlinearForceAndStiffness(mu, r, zeroU).K;
    }

    /**
     * Mapped non-linear internal forces and tangent stiffness assembly via pullback coordinates, optionally using ECSW hyper-reduction
     */
    assembleMappedNonlinearForceAndStiffness(mu, r, u, useECSW = false) {
        const nU = this.referencePatch.controlPoints.length;
        const nV = this.referencePatch.controlPoints[0].length;
        const nDofs = nU * nV * 2;

        const K = Array.from({ length: nDofs }, () => new Float64Array(nDofs).fill(0));
        const F_int = new Float64Array(nDofs).fill(0);
        const D = this.getPlaneStressD();

        const H = this.H;
        const sigma = Math.max(r, 0.4);

        // Identify active elements and their respective weights
        const activeElements = useECSW ? this.ecswElements : Array.from({ length: this.precomputedGauss.length }, (_, i) => i);
        const weights = useECSW ? this.ecswWeights : Array(this.precomputedGauss.length).fill(1.0);

        for (let idx = 0; idx < activeElements.length; idx++) {
            const eIdx = activeElements[idx];
            const w_e = weights[idx];
            const elementData = this.precomputedGauss[eIdx];

            for (let g = 0; g < elementData.gaussPoints.length; g++) {
                const gp = elementData.gaussPoints[g];
                const { hx, hy, detJ_ref, weightFactor, activeNodes } = gp;

                // Analytical pullback formula
                const dist = Math.abs(hx - mu);
                const disp = r * Math.exp(-0.5 * Math.pow(dist / sigma, 2));
                const dispDeriv = -((hx - mu) / (sigma * sigma)) * disp;

                const detJphi = 1.0 - (2.0 * disp / H);
                const safeDetJphi = Math.abs(detJphi) < 1e-12 ? 1e-12 : detJphi;

                const shearTerm = (2.0 / H) * hy * dispDeriv / safeDetJphi;
                const yTerm = 1.0 / safeDetJphi;

                // Physical shape derivatives
                const dRdx_phys = new Float64Array(activeNodes.length);
                const dRdy_phys = new Float64Array(activeNodes.length);
                for (let a = 0; a < activeNodes.length; a++) {
                    const node = activeNodes[a];
                    dRdx_phys[a] = node.dRdx_ref + shearTerm * node.dRdy_ref;
                    dRdy_phys[a] = yTerm * node.dRdy_ref;
                }

                // Compute displacement gradients: du/dx, du/dy, dv/dx, dv/dy
                let dudx = 0, dudy = 0, dvdx = 0, dvdy = 0;
                for (let a = 0; a < activeNodes.length; a++) {
                    const node = activeNodes[a];
                    const ux = u[node.dofIdx];
                    const uy = u[node.dofIdx + 1];
                    dudx += dRdx_phys[a] * ux;
                    dudy += dRdy_phys[a] * ux;
                    dvdx += dRdx_phys[a] * uy;
                    dvdy += dRdy_phys[a] * uy;
                }

                // Green-Lagrange Strain Vector E = [Exx, Eyy, 2Exy]
                const Exx = dudx + 0.5 * (dudx * dudx + dvdx * dvdx);
                const Eyy = dvdy + 0.5 * (dudy * dudy + dvdy * dvdy);
                const Exy2 = (dudy + dvdx) + (dudx * dudy + dvdx * dvdy); // 2Exy

                // 2nd Piola-Kirchhoff Stress S = D * E
                const Sxx = D[0][0] * Exx + D[0][1] * Eyy;
                const Syy = D[1][0] * Exx + D[1][1] * Eyy;
                const Sxy = D[2][2] * Exy2;

                const factor = w_e * safeDetJphi * detJ_ref * weightFactor * this.thickness;

                // Nonlinear strain-displacement matrix B_NL for each active node
                const B_NL = Array(activeNodes.length).fill(0).map(() => [[0, 0], [0, 0], [0, 0]]);
                for (let a = 0; a < activeNodes.length; a++) {
                    const dx = dRdx_phys[a];
                    const dy = dRdy_phys[a];
                    B_NL[a][0][0] = (1.0 + dudx) * dx;
                    B_NL[a][0][1] = dvdx * dx;
                    B_NL[a][1][0] = dudy * dy;
                    B_NL[a][1][1] = (1.0 + dvdy) * dy;
                    B_NL[a][2][0] = (1.0 + dudx) * dy + dudy * dx;
                    B_NL[a][2][1] = (1.0 + dvdy) * dx + dvdx * dy;
                }

                // Accumulate Internal Force F_int
                for (let a = 0; a < activeNodes.length; a++) {
                    const node = activeNodes[a];
                    const Ba = B_NL[a];
                    F_int[node.dofIdx]     += (Ba[0][0] * Sxx + Ba[1][0] * Syy + Ba[2][0] * Sxy) * factor;
                    F_int[node.dofIdx + 1] += (Ba[0][1] * Sxx + Ba[1][1] * Syy + Ba[2][1] * Sxy) * factor;
                }

                // Accumulate Tangent Stiffness K = K_material + K_geometric
                for (let a = 0; a < activeNodes.length; a++) {
                    const na = activeNodes[a];
                    const Ba = B_NL[a];
                    const dx_a = dRdx_phys[a];
                    const dy_a = dRdy_phys[a];

                    for (let b = 0; b < activeNodes.length; b++) {
                        const nb = activeNodes[b];
                        const Bb = B_NL[b];
                        const dx_b = dRdx_phys[b];
                        const dy_b = dRdy_phys[b];

                        // 1. Material tangent stiffness (Ba' * D * Bb)
                        for (let i = 0; i < 2; i++) {
                            for (let j = 0; j < 2; j++) {
                                let k_mat = 0;
                                for (let row = 0; row < 3; row++) {
                                    for (let col = 0; col < 3; col++) {
                                        k_mat += Ba[row][i] * D[row][col] * Bb[col][j];
                                    }
                                }
                                K[na.dofIdx + i][nb.dofIdx + j] += k_mat * factor;
                            }
                        }

                        // 2. Geometric stiffness (initial stress)
                        const k_geo = (dx_a * Sxx * dx_b + dy_a * Syy * dy_b + dx_a * Sxy * dy_b + dy_a * Sxy * dx_b) * factor;
                        K[na.dofIdx][nb.dofIdx] += k_geo;
                        K[na.dofIdx + 1][nb.dofIdx + 1] += k_geo;
                    }
                }
            }
        }

        // Apply boundary penalty stabilization
        const solver = new window.IGA2DSolver(this.engine);
        solver.applyPenaltyConstraints(K, this.referencePatch);

        return { K, F_int };
    }

    assembleMappedStiffness(mu, r, useECSW = false) {
        const nDofs = this.referencePatch.controlPoints.length * this.referencePatch.controlPoints[0].length * 2;
        const zeroU = new Float64Array(nDofs);
        return this.assembleMappedNonlinearForceAndStiffness(mu, r, zeroU, useECSW).K;
    }

    getElementNonlinearInternalForce(mu, r, u, eIdx) {
        const nU = this.referencePatch.controlPoints.length;
        const nV = this.referencePatch.controlPoints[0].length;
        const nDofs = nU * nV * 2;
        const F_int_e = new Float64Array(nDofs).fill(0);
        const D = this.getPlaneStressD();
        const H = this.H;
        const sigma = Math.max(r, 0.4);

        const elementData = this.precomputedGauss[eIdx];

        for (let g = 0; g < elementData.gaussPoints.length; g++) {
            const gp = elementData.gaussPoints[g];
            const { hx, hy, detJ_ref, weightFactor, activeNodes } = gp;

            // Pullback mapping terms
            const dist = Math.abs(hx - mu);
            const disp = r * Math.exp(-0.5 * Math.pow(dist / sigma, 2));
            const dispDeriv = -((hx - mu) / (sigma * sigma)) * disp;

            const detJphi = 1.0 - (2.0 * disp / H);
            const safeDetJphi = Math.abs(detJphi) < 1e-12 ? 1e-12 : detJphi;

            const shearTerm = (2.0 / H) * hy * dispDeriv / safeDetJphi;
            const yTerm = 1.0 / safeDetJphi;

            // Physical shape derivatives
            const dRdx_phys = new Float64Array(activeNodes.length);
            const dRdy_phys = new Float64Array(activeNodes.length);
            for (let a = 0; a < activeNodes.length; a++) {
                const node = activeNodes[a];
                dRdx_phys[a] = node.dRdx_ref + shearTerm * node.dRdy_ref;
                dRdy_phys[a] = yTerm * node.dRdy_ref;
            }

            // Compute displacement gradients
            let dudx = 0, dudy = 0, dvdx = 0, dvdy = 0;
            for (let a = 0; a < activeNodes.length; a++) {
                const node = activeNodes[a];
                const ux = u[node.dofIdx];
                const uy = u[node.dofIdx + 1];
                dudx += dRdx_phys[a] * ux;
                dudy += dRdy_phys[a] * ux;
                dvdx += dRdx_phys[a] * uy;
                dvdy += dRdy_phys[a] * uy;
            }

            // Green-Lagrange Strain
            const Exx = dudx + 0.5 * (dudx * dudx + dvdx * dvdx);
            const Eyy = dvdy + 0.5 * (dudy * dudy + dvdy * dvdy);
            const Exy2 = (dudy + dvdx) + (dudx * dudy + dvdx * dvdy);

            // PK2 Stress
            const Sxx = D[0][0] * Exx + D[0][1] * Eyy;
            const Syy = D[1][0] * Exx + D[1][1] * Eyy;
            const Sxy = D[2][2] * Exy2;

            const factor = safeDetJphi * detJ_ref * weightFactor * this.thickness;

            // B_NL
            const B_NL = Array(activeNodes.length).fill(0).map(() => [[0, 0], [0, 0], [0, 0]]);
            for (let a = 0; a < activeNodes.length; a++) {
                const dx = dRdx_phys[a];
                const dy = dRdy_phys[a];
                B_NL[a][0][0] = (1.0 + dudx) * dx;
                B_NL[a][0][1] = dvdx * dx;
                B_NL[a][1][0] = dudy * dy;
                B_NL[a][1][1] = (1.0 + dvdy) * dy;
                B_NL[a][2][0] = (1.0 + dudx) * dy + dudy * dx;
                B_NL[a][2][1] = (1.0 + dvdy) * dx + dvdx * dy;
            }

            for (let a = 0; a < activeNodes.length; a++) {
                const node = activeNodes[a];
                const Ba = B_NL[a];
                F_int_e[node.dofIdx]     += (Ba[0][0] * Sxx + Ba[1][0] * Syy + Ba[2][0] * Sxy) * factor;
                F_int_e[node.dofIdx + 1] += (Ba[0][1] * Sxx + Ba[1][1] * Syy + Ba[2][1] * Sxy) * factor;
            }
        }
        return F_int_e;
    }

    /**
     * Train the reference-mapped ECSW weights live and build Gram-Schmidt orthonormal POD basis
     */
    /**
     * Offline ROM training for the current shape (mu, r):
     *   1. Snapshots: nonlinear static solves (with load stepping) for tip and mid-span loads,
     *      both directions, up to the largest force amplitude on the slider.
     *   2. Reduced basis Phi: POD of the snapshots (method of snapshots).
     *   3. ECSW: element weights from non-negative least squares (Lawson-Hanson) so that the
     *      weighted sum of reduced element forces reproduces the full reduced force on every snapshot.
     * Runs on every mu / r change, so it is kept to ~16 static solves on the reference mesh.
     */
    trainECSW() {
        const nU = this.referencePatch.controlPoints.length;
        const nV = this.referencePatch.controlPoints[0].length;
        const nDofs = nU * nV * 2;

        // 1. Snapshot collection (load sweep, warm-started from the previous level)
        const snapshots = [];
        const levels = this.romTrainingLevels;
        for (const col of [nU - 1, Math.floor(nU / 2)]) {
            for (const sign of [1, -1]) {
                let u = new Float64Array(nDofs);
                for (let l = 1; l <= levels; l++) {
                    const F = new Float64Array(nDofs);
                    for (let j = 0; j < nV; j++) {
                        F[(col * nV + j) * 2 + 1] = sign * this.romTrainingMaxAmp * (l / levels) / nV;
                    }
                    u = this.solveStaticMapped(F, u);
                    snapshots.push(u);
                }
            }
        }

        // 2. POD basis
        const { Phi, energy } = this.computePOD(snapshots, this.romModes);
        for (const phi of Phi) {
            for (let j = 0; j < nV; j++) { phi[j * 2] = 0; phi[j * 2 + 1] = 0; } // clamped DOFs
        }
        this.Phi = Phi;
        this.podEnergy = energy;
        this.qMapped = new Float64Array(Phi.length);
        this.dqMapped = new Float64Array(Phi.length);
        this.d2qMapped = new Float64Array(Phi.length);

        // 3. ECSW weights: column e stacks Phi^T f_e(u_s) over all snapshots s
        const nElements = this.precomputedGauss.length;
        const columns = [];
        for (let e = 0; e < nElements; e++) {
            const col = [];
            for (const u of snapshots) {
                const fe = this.getElementNonlinearInternalForce(this.mu, this.r, u, e);
                for (const phi of Phi) {
                    let v = 0;
                    for (let i = 0; i < nDofs; i++) v += phi[i] * fe[i];
                    col.push(v);
                }
            }
            columns.push(Float64Array.from(col));
        }
        const target = new Float64Array(columns[0].length);
        for (const col of columns) for (let i = 0; i < target.length; i++) target[i] += col[i];

        const { w, relResidual } = this.solveNNLS(columns, target, this.ecswTolerance);
        this.ecswElements = [];
        this.ecswWeights = [];
        w.forEach((we, e) => { if (we > 0) { this.ecswElements.push(e); this.ecswWeights.push(we); } });
        this.ecswFitError = relResidual;

        console.log(`[ROM] ${snapshots.length} snapshots -> ${Phi.length} POD modes (energy ${(energy * 100).toFixed(4)}%) | ECSW ${this.ecswElements.length}/${nElements} elements, force fit error ${(relResidual * 100).toFixed(3)}%`);
    }

    /**
     * Nonlinear static solve on the mapped reference domain (Newton-Raphson), warm-started from u0.
     */
    solveStaticMapped(F, u0) {
        const nDofs = F.length;
        const u = Float64Array.from(u0);
        const igaSolver = new window.IGA2DSolver(this.engine);
        let fNorm = 0;
        for (let i = 0; i < nDofs; i++) fNorm += F[i] * F[i];
        fNorm = Math.sqrt(fNorm) || 1;

        for (let iter = 0; iter < 20; iter++) {
            const { K, F_int } = this.assembleMappedNonlinearForceAndStiffness(this.mu, this.r, u, false);
            const R = new Float64Array(nDofs);
            for (let i = 0; i < nDofs; i++) R[i] = F[i] - F_int[i];
            this.applyClamping(K, R);
            let rNorm = 0;
            for (let i = 0; i < nDofs; i++) rNorm += R[i] * R[i];
            if (Math.sqrt(rNorm) < 1e-8 * fNorm) break;
            const du = igaSolver.gaussianElimination(K, R);
            for (let i = 0; i < nDofs; i++) u[i] += du[i];
        }
        return u;
    }

    /**
     * POD by the method of snapshots: eigen-decomposition of the snapshot correlation matrix.
     * Returns the k leading orthonormal modes and the fraction of snapshot energy they capture.
     */
    computePOD(snapshots, k) {
        const ns = snapshots.length;
        const nd = snapshots[0].length;
        const C = snapshots.map(a => snapshots.map(b => {
            let s = 0;
            for (let i = 0; i < nd; i++) s += a[i] * b[i];
            return s;
        }));
        const { values, vectors } = this.symmetricEigen(C);
        const order = values.map((v, i) => [v, i]).sort((x, y) => y[0] - x[0]);
        const total = order.reduce((acc, [v]) => acc + Math.max(v, 0), 0) || 1;
        const kEff = Math.min(k, ns);

        const Phi = [];
        let captured = 0;
        for (let m = 0; m < kEff; m++) {
            const [lambda, j] = order[m];
            if (lambda <= 1e-14 * total) break;
            const phi = new Float64Array(nd);
            for (let s = 0; s < ns; s++) {
                const c = vectors[s][j];
                for (let i = 0; i < nd; i++) phi[i] += c * snapshots[s][i];
            }
            let norm = 0;
            for (let i = 0; i < nd; i++) norm += phi[i] * phi[i];
            norm = Math.sqrt(norm);
            for (let i = 0; i < nd; i++) phi[i] /= norm;
            Phi.push(phi);
            captured += lambda;
        }
        return { Phi, energy: captured / total };
    }

    /**
     * Cyclic Jacobi eigen-decomposition of a small symmetric matrix.
     * Returns eigenvalues and eigenvectors (vectors[i][j] = component i of eigenvector j).
     */
    symmetricEigen(A) {
        const n = A.length;
        const a = A.map(row => Array.from(row));
        const V = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
        for (let sweep = 0; sweep < 100; sweep++) {
            let off = 0;
            for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i][j] * a[i][j];
            if (off < 1e-30) break;
            for (let p = 0; p < n; p++) {
                for (let q = p + 1; q < n; q++) {
                    if (Math.abs(a[p][q]) < 1e-300) continue;
                    const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                    const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
                    const c = 1 / Math.sqrt(t * t + 1), s = t * c;
                    for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
                    for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
                    for (let k = 0; k < n; k++) { const x = V[k][p], y = V[k][q]; V[k][p] = c * x - s * y; V[k][q] = s * x + c * y; }
                }
            }
        }
        return { values: a.map((row, i) => row[i]), vectors: V };
    }

    /**
     * Lawson-Hanson non-negative least squares: min ||A w - b||  s.t.  w >= 0.
     * A is given by columns (columns[e] = column e). Stops when ||A w - b|| <= tolRel * ||b||,
     * which keeps the active set (the ECSW elements) small.
     */
    solveNNLS(columns, b, tolRel = 1e-4, maxIter = 200) {
        const n = columns.length, m = b.length;
        const w = new Float64Array(n);
        const passive = new Set();
        const dot = (x, y) => { let s = 0; for (let i = 0; i < m; i++) s += x[i] * y[i]; return s; };
        const residual = () => {
            const r = Float64Array.from(b);
            for (const j of passive) for (let i = 0; i < m; i++) r[i] -= w[j] * columns[j][i];
            return r;
        };
        const norm = (x) => Math.sqrt(dot(x, x));
        const leastSquares = (idx) => {
            const k = idx.length;
            const A = idx.map(p => idx.map(q => dot(columns[p], columns[q])));
            const y = idx.map(p => dot(columns[p], b));
            for (let i = 0; i < k; i++) {
                let piv = i;
                for (let r = i + 1; r < k; r++) if (Math.abs(A[r][i]) > Math.abs(A[piv][i])) piv = r;
                [A[i], A[piv]] = [A[piv], A[i]];
                [y[i], y[piv]] = [y[piv], y[i]];
                for (let r = i + 1; r < k; r++) {
                    const f = A[r][i] / A[i][i];
                    for (let c = i; c < k; c++) A[r][c] -= f * A[i][c];
                    y[r] -= f * y[i];
                }
            }
            const z = new Array(k).fill(0);
            for (let i = k - 1; i >= 0; i--) {
                let s = y[i];
                for (let c = i + 1; c < k; c++) s -= A[i][c] * z[c];
                z[i] = s / A[i][i];
            }
            return z;
        };

        const bNorm = norm(b) || 1;
        for (let outer = 0; outer < maxIter; outer++) {
            const r = residual();
            if (norm(r) <= tolRel * bNorm) break;
            let best = -1, bestGrad = 0;
            for (let j = 0; j < n; j++) {
                if (passive.has(j)) continue;
                const g = dot(columns[j], r);
                if (g > bestGrad) { bestGrad = g; best = j; }
            }
            if (best < 0) break;
            passive.add(best);

            for (let inner = 0; inner < maxIter; inner++) {
                const idx = [...passive];
                const z = leastSquares(idx);
                if (z.every(v => v > 0)) { idx.forEach((j, i) => { w[j] = z[i]; }); break; }
                let alpha = Infinity;
                idx.forEach((j, i) => { if (z[i] <= 0) alpha = Math.min(alpha, w[j] / (w[j] - z[i])); });
                idx.forEach((j, i) => {
                    w[j] += alpha * (z[i] - w[j]);
                    if (w[j] <= 1e-14) { w[j] = 0; passive.delete(j); }
                });
            }
        }
        return { w, relResidual: norm(residual()) / bNorm };
    }

    /**
     * Compute a simple diagonal lumped mass matrix
     */
    assembleMassMatrix() {
        const nU = this.referencePatch.controlPoints.length;
        const nV = this.referencePatch.controlPoints[0].length;
        const nDofs = nU * nV * 2;

        const M = new Float64Array(nDofs).fill(0);
        
        const volume = this.L * this.H * this.thickness;
        const totalMass = this.rho * volume;
        const nodalMass = totalMass / (nU * nV);

        for (let i = 0; i < nDofs; i++) {
            M[i] = nodalMass;
        }

        return M;
    }

    /**
     * Apply Dirichlet Clamping boundary conditions (left edge x=0)
     */
    applyClamping(K_eff, R) {
        const nV = this.referencePatch.controlPoints[0].length;
        for (let j = 0; j < nV; j++) {
            const baseDof = j * 2;
            K_eff[baseDof][baseDof] = 1e30;
            R[baseDof] = 0.0;
            K_eff[baseDof + 1][baseDof + 1] = 1e30;
            R[baseDof + 1] = 0.0;
        }
    }

    /**
     * Assemble dynamic forces at right edge
     */
    calculateExternalForceVector(t) {
        const nU = this.referencePatch.controlPoints.length;
        const nV = this.referencePatch.controlPoints[0].length;
        const nDofs = nU * nV * 2;
        const F = new Float64Array(nDofs).fill(0);

        const dynamicLoad = this.forceAmp * Math.sin(this.forceFreq * t);

        for (let j = 0; j < nV; j++) {
            const idx = ((nU - 1) * nV + j) * 2; 
            F[idx + 1] = dynamicLoad / nV;
        }
        return F;
    }

    /**
     * Implicit Newmark-beta Transient Dynamics Step
     */
    stepDynamics(mu, r, runNaive = true, runMapped = true) {
        this.time += this.dt;

        // Mass and Damping matrix
        const M = this.assembleMassMatrix();
        const nDofs = M.length;

        // Newmark Parameters
        const beta = 0.25;
        const gamma = 0.5;

        const factorK = 1.0 + (gamma * this.betaK) / (beta * this.dt);
        const factorM = 1.0 / (beta * this.dt * this.dt) + (gamma * this.alphaM) / (beta * this.dt);
        const F_ext = this.calculateExternalForceVector(this.time);
        const maxIter = 5;
        const tol = 1e-3;

        let KNaive = null;

        let tNaiveAssembly = 0;
        // Naive domain switched off in the UI: skip its solve so its state (and view) stays frozen
        if (runNaive) {
            // NAIVE FOM SOLVE (Newton-Raphson Loop)
            const tNaiveStart = performance.now();
            const uPredN = new Float64Array(nDofs);
            const vPredN = new Float64Array(nDofs);
            for (let i = 0; i < nDofs; i++) {
                uPredN[i] = this.uNaive[i] + this.dt * this.vNaive[i] + (this.dt * this.dt) * (0.5 - beta) * this.aNaive[i];
                vPredN[i] = this.vNaive[i] + this.dt * (1.0 - gamma) * this.aNaive[i];
            }

            let uN = new Float64Array(uPredN);
            let vN = new Float64Array(vPredN);
            let aN = new Float64Array(this.aNaive);

            const updateNaiveState = (uCurrent) => {
                for (let i = 0; i < nDofs; i++) {
                    aN[i] = (uCurrent[i] - this.uNaive[i] - this.dt * this.vNaive[i]) / (beta * this.dt * this.dt) - (this.aNaive[i] * (0.5 - beta) / beta);
                    vN[i] = vPredN[i] + gamma * this.dt * aN[i];
                }
            };

            for (let iter = 0; iter < maxIter; iter++) {
                updateNaiveState(uN);
                const { K: KNaive_temp, F_int: F_intN } = this.assembleNaiveNonlinearForceAndStiffness(mu, r, uN);
                KNaive = KNaive_temp;
                
                // Residual: RN = F_ext - F_intN - M * aN - C * vN
                const RN = new Float64Array(nDofs);
                for (let i = 0; i < nDofs; i++) {
                    let cv_i = this.alphaM * M[i] * vN[i];
                    for (let j = 0; j < nDofs; j++) {
                        cv_i += this.betaK * KNaive[i][j] * vN[j];
                    }
                    RN[i] = F_ext[i] - F_intN[i] - M[i] * aN[i] - cv_i;
                }

                // Zero out Dirichlet BCs in residual for norm evaluation
                let rNorm = 0;
                const nV = this.referencePatch.controlPoints[0].length;
                for (let j = 0; j < nV; j++) {
                    RN[j * 2] = 0;
                    RN[j * 2 + 1] = 0;
                }
                for (let i = 0; i < nDofs; i++) rNorm += RN[i] * RN[i];
                rNorm = Math.sqrt(rNorm);

                if (rNorm < tol && iter > 0) break;

                const K_effN = Array.from({ length: nDofs }, () => new Float64Array(nDofs).fill(0));
                for (let i = 0; i < nDofs; i++) {
                    for (let j = 0; j < nDofs; j++) K_effN[i][j] = KNaive[i][j] * factorK;
                    K_effN[i][i] += M[i] * factorM;
                }
                this.applyClamping(K_effN, RN);
                
                const igaSolver = new window.IGA2DSolver(this.engine);
                const duNaive = igaSolver.gaussianElimination(K_effN, RN);

                for (let i = 0; i < nDofs; i++) {
                    uN[i] += duNaive[i];
                }
            }
            updateNaiveState(uN);
            this.uNaive.set(uN);
            this.vNaive.set(vN);
            this.aNaive.set(aN);

            const tNaiveEnd = performance.now();
            tNaiveAssembly = tNaiveEnd - tNaiveStart;
        }

        // MAPPED SOLVE
        const tMappedStart = performance.now();
        const igaSolver = new window.IGA2DSolver(this.engine);
        if (!runMapped) {
            // Mapped domain switched off in the UI: skip its solve so its state (and view) stays frozen
        } else if (this.mappedSolverType === 'ECSW' || this.mappedSolverType === 'Galerkin') {
            // REDUCED ORDER MODEL SOLVE (ECSW or Standard Galerkin)
            const useECSWAssembly = (this.mappedSolverType === 'ECSW');
            const nModes = this.Phi.length;
            
            const qPred = new Float64Array(nModes);
            const dqPred = new Float64Array(nModes);
            for (let i = 0; i < nModes; i++) {
                qPred[i] = this.qMapped[i] + this.dt * this.dqMapped[i] + (this.dt * this.dt) * (0.5 - beta) * this.d2qMapped[i];
                dqPred[i] = this.dqMapped[i] + this.dt * (1.0 - gamma) * this.d2qMapped[i];
            }

            const Fr_ext = new Float64Array(nModes);
            for (let rIdx = 0; rIdx < nModes; rIdx++) {
                let fVal = 0;
                for (let d = 0; d < nDofs; d++) {
                    fVal += this.Phi[rIdx][d] * F_ext[d];
                }
                Fr_ext[rIdx] = fVal;
            }

            let qM = new Float64Array(qPred);
            let dqM = new Float64Array(dqPred);
            let d2qM = new Float64Array(this.d2qMapped);
            let uM_temp = new Float64Array(nDofs);

            const updateReducedState = (qCurrent) => {
                for (let i = 0; i < nModes; i++) {
                    d2qM[i] = (qCurrent[i] - this.qMapped[i] - this.dt * this.dqMapped[i]) / (beta * this.dt * this.dt) - (this.d2qMapped[i] * (0.5 - beta) / beta);
                    dqM[i] = dqPred[i] + gamma * this.dt * d2qM[i];
                }
                uM_temp.fill(0);
                for (let i = 0; i < nDofs; i++) {
                    for (let m = 0; m < nModes; m++) {
                        uM_temp[i] += this.Phi[m][i] * qCurrent[m];
                    }
                }
            };

            const Mr = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
            for (let rIdx = 0; rIdx < nModes; rIdx++) {
                const phiR = this.Phi[rIdx];
                for (let cIdx = 0; cIdx < nModes; cIdx++) {
                    const phiC = this.Phi[cIdx];
                    let mVal = 0;
                    for (let d = 0; d < nDofs; d++) {
                        mVal += phiR[d] * M[d] * phiC[d];
                    }
                    Mr[rIdx][cIdx] = mVal;
                }
            }

            for (let iter = 0; iter < maxIter; iter++) {
                updateReducedState(qM);

                // Assemble tangent stiffness and internal forces at current reconstructed displacement
                const { K: KMappedECSW, F_int: F_intM } = this.assembleMappedNonlinearForceAndStiffness(mu, r, uM_temp, useECSWAssembly);

                // Project Tangent Stiffness onto Reduced space
                const Kr = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                for (let rIdx = 0; rIdx < nModes; rIdx++) {
                    const phiR = this.Phi[rIdx];
                    for (let cIdx = 0; cIdx < nModes; cIdx++) {
                        const phiC = this.Phi[cIdx];
                        let kVal = 0;
                        for (let d = 0; d < nDofs; d++) {
                            let kCol = 0;
                            for (let col = 0; col < nDofs; col++) {
                                kCol += KMappedECSW[d][col] * phiC[col];
                            }
                            kVal += phiR[d] * kCol;
                        }
                        Kr[rIdx][cIdx] = kVal;
                    }
                }

                // Project Internal Forces onto Reduced space
                const Fr_int = new Float64Array(nModes);
                for (let rIdx = 0; rIdx < nModes; rIdx++) {
                    let fVal = 0;
                    for (let d = 0; d < nDofs; d++) {
                        fVal += this.Phi[rIdx][d] * F_intM[d];
                    }
                    Fr_int[rIdx] = fVal;
                }

                // Rayleigh Damping: C_r = alpha * M_r + beta * K_r
                const Cr = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                for (let i = 0; i < nModes; i++) {
                    for (let j = 0; j < nModes; j++) {
                        Cr[i][j] = this.alphaM * Mr[i][j] + this.betaK * Kr[i][j];
                    }
                }

                // Reduced Residual: Rr = Fr_ext - Fr_int - Mr * d2qM - Cr * dqM
                const Rr = new Float64Array(nModes);
                for (let i = 0; i < nModes; i++) {
                    let dampingTerm = 0;
                    let massTerm = 0;
                    for (let j = 0; j < nModes; j++) {
                        dampingTerm += Cr[i][j] * dqM[j];
                        massTerm += Mr[i][j] * d2qM[j];
                    }
                    Rr[i] = Fr_ext[i] - Fr_int[i] - massTerm - dampingTerm;
                }

                let rNorm = 0;
                for (let i = 0; i < nModes; i++) rNorm += Rr[i] * Rr[i];
                rNorm = Math.sqrt(rNorm);
                if (rNorm < tol && iter > 0) break;

                const K_eff_r = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                for (let i = 0; i < nModes; i++) {
                    for (let j = 0; j < nModes; j++) {
                        K_eff_r[i][j] = Kr[i][j] * factorK + Mr[i][j] * factorM;
                    }
                }

                // Solve system using the core solver's Gaussian elimination
                const dq = igaSolver.gaussianElimination(K_eff_r, Rr);

                for (let i = 0; i < nModes; i++) {
                    qM[i] += dq[i];
                }
            }

            updateReducedState(qM);
            this.qMapped.set(qM);
            this.dqMapped.set(dqM);
            this.d2qMapped.set(d2qM);
            this.uMapped.set(uM_temp);
            this.vMapped.fill(0);
            this.aMapped.fill(0);
            for (let i = 0; i < nDofs; i++) {
                for (let m = 0; m < nModes; m++) {
                    this.vMapped[i] += this.Phi[m][i] * this.dqMapped[m];
                    this.aMapped[i] += this.Phi[m][i] * this.d2qMapped[m];
                }
            }

        } else {
            // FULL ORDER MODEL MAPPED SOLVE
            const uPredM = new Float64Array(nDofs);
            const vPredM = new Float64Array(nDofs);
            for (let i = 0; i < nDofs; i++) {
                uPredM[i] = this.uMapped[i] + this.dt * this.vMapped[i] + (this.dt * this.dt) * (0.5 - beta) * this.aMapped[i];
                vPredM[i] = this.vMapped[i] + this.dt * (1.0 - gamma) * this.aMapped[i];
            }

            let uM = new Float64Array(uPredM);
            let vM = new Float64Array(vPredM);
            let aM = new Float64Array(this.aMapped);

            const updateMappedState = (uCurrent) => {
                for (let i = 0; i < nDofs; i++) {
                    aM[i] = (uCurrent[i] - this.uMapped[i] - this.dt * this.vMapped[i]) / (beta * this.dt * this.dt) - (this.aMapped[i] * (0.5 - beta) / beta);
                    vM[i] = vPredM[i] + gamma * this.dt * aM[i];
                }
            };

            for (let iter = 0; iter < maxIter; iter++) {
                updateMappedState(uM);
                const { K: KMapped, F_int: F_intM } = this.assembleMappedNonlinearForceAndStiffness(mu, r, uM, false);

                // Residual: RM = F_ext - F_intM - M * aM - C * vM
                const RM = new Float64Array(nDofs);
                for (let i = 0; i < nDofs; i++) {
                    let cv_i = this.alphaM * M[i] * vM[i];
                    for (let j = 0; j < nDofs; j++) {
                        cv_i += this.betaK * KMapped[i][j] * vM[j];
                    }
                    RM[i] = F_ext[i] - F_intM[i] - M[i] * aM[i] - cv_i;
                }

                let rNorm = 0;
                const nV = this.referencePatch.controlPoints[0].length;
                for (let j = 0; j < nV; j++) {
                    RM[j * 2] = 0;
                    RM[j * 2 + 1] = 0;
                }
                for (let i = 0; i < nDofs; i++) rNorm += RM[i] * RM[i];
                rNorm = Math.sqrt(rNorm);

                if (rNorm < tol && iter > 0) break;

                const K_effM = Array.from({ length: nDofs }, () => new Float64Array(nDofs).fill(0));
                for (let i = 0; i < nDofs; i++) {
                    for (let j = 0; j < nDofs; j++) K_effM[i][j] = KMapped[i][j] * factorK;
                    K_effM[i][i] += M[i] * factorM;
                }
                this.applyClamping(K_effM, RM);

                const duMapped = igaSolver.gaussianElimination(K_effM, RM);
                for (let i = 0; i < nDofs; i++) {
                    uM[i] += duMapped[i];
                }
            }
            updateMappedState(uM);
            this.uMapped.set(uM);
            this.vMapped.set(vM);
            this.aMapped.set(aM);
        }
        
        const tMappedEnd = performance.now();
        const tMappedAssembly = tMappedEnd - tMappedStart;

        // Mathematical Verifier & Real-time Relative L2 Error tracker
        this.stepCount++;
        let sumSqDiff = 0;
        let sumSqFOM = 0;
        for (let i = 0; i < nDofs; i++) {
            const diff = this.uMapped[i] - this.uNaive[i];
            sumSqDiff += diff * diff;
            sumSqFOM += this.uNaive[i] * this.uNaive[i];
        }
        const relL2Error = Math.sqrt(sumSqDiff) / (Math.sqrt(sumSqFOM) || 1e-6);

        // Tip deflection at the right-most edge (Y direction)
        const nU = this.referencePatch.controlPoints.length;
        const nV = this.referencePatch.controlPoints[0].length;
        let tipNaive = 0;
        let tipMapped = 0;
        for (let j = 0; j < nV; j++) {
            const idx = ((nU - 1) * nV + j) * 2 + 1;
            tipNaive += this.uNaive[idx];
            tipMapped += this.uMapped[idx];
        }
        tipNaive /= nV;
        tipMapped /= nV;

        if (runNaive && runMapped && this.stepCount % 10 === 0) {
            // Recompute Kr and KrFull for verification display
            const KMappedECSW = this.assembleMappedStiffness(mu, r, true);
            const KMappedFull = this.assembleMappedStiffness(mu, r, false);
            let kr_ecsw = 0;
            let kr_full = 0;
            const phi0 = this.Phi[0];
            const nDofs = phi0.length;
            for (let d = 0; d < nDofs; d++) {
                let kCol_ecsw = 0, kCol_full = 0;
                for (let col = 0; col < nDofs; col++) {
                    kCol_ecsw += KMappedECSW[d][col] * phi0[col];
                    kCol_full += KMappedFull[d][col] * phi0[col];
                }
                kr_ecsw += phi0[d] * kCol_ecsw;
                kr_full += phi0[d] * kCol_full;
            }

            console.log(`[Verification Step ${this.stepCount}] Tip Deflection -> Naive FOM: ${tipNaive.toFixed(5)} mm | Mapped ROM/ECSW: ${tipMapped.toFixed(5)} mm | Kr (ECSW): ${kr_ecsw.toFixed(4)} | Kr (Full): ${kr_full.toFixed(4)} | Relative L2 Error: ${(relL2Error * 100).toFixed(3)}%`);
            
            if (this.stepCount === 10) {
                console.log("================= ECSW ROM DIAGNOSTIC REPORT =================");
                console.log(`Phi Mode 1 Tip (Y): ${this.Phi[0][((nU - 1) * nV + (nV - 1)) * 2 + 1].toFixed(5)}`);
                console.log(`Phi Mode 2 Tip (X): ${this.Phi[1][((nU - 1) * nV + (nV - 1)) * 2].toFixed(5)}`);
                console.log("qMapped coordinates:", Array.from(this.qMapped).map(v => v.toFixed(6)));
                console.log("d2qMapped coordinates:", Array.from(this.d2qMapped).map(v => v.toFixed(6)));
                
                // Print reduced force
                const F_ext = this.calculateExternalForceVector(this.time);
                const Fr_ext = [0, 0];
                for (let r = 0; r < 2; r++) {
                    for (let d = 0; d < nDofs; d++) Fr_ext[r] += this.Phi[r][d] * F_ext[d];
                }
                console.log(`Projected Ext Force Fr_ext: [${Fr_ext[0].toFixed(4)}, ${Fr_ext[1].toFixed(4)}]`);
                
                // Print FOM diagonal scaling
                if (KNaive) console.log(`FOM Stiffness Diagonal KNaive[50][50]: ${KNaive[50][50].toFixed(4)}`);
                console.log(`FOM Mass Diagonal M[50]: ${M[50].toFixed(4)}`);
                console.log(`factorK: ${factorK.toFixed(4)} | factorM: ${factorM.toFixed(4)}`);
                if (KNaive) console.log(`Stiffness Term KNaive[50][50] * factorK: ${(KNaive[50][50] * factorK).toFixed(4)}`);
                console.log(`Mass Term M[50] * factorM: ${(M[50] * factorM).toFixed(4)}`);
                
                // Frequency Analysis: compare natural frequencies
                const KMappedECSW_diag = this.assembleMappedStiffness(mu, r, true);
                const KMappedFull_diag = this.assembleMappedStiffness(mu, r, false);
                const M_diag = this.assembleMassMatrix();
                const nDofs_freq = M_diag.length;
                const phi0_freq = this.Phi[0];
                let mr00 = 0, kr_ecsw_00 = 0, kr_full_00 = 0;
                for (let d = 0; d < nDofs_freq; d++) {
                    mr00 += phi0_freq[d] * M_diag[d] * phi0_freq[d];
                    let kCol_e = 0, kCol_f = 0;
                    for (let col = 0; col < nDofs_freq; col++) {
                        kCol_e += KMappedECSW_diag[d][col] * phi0_freq[col];
                        kCol_f += KMappedFull_diag[d][col] * phi0_freq[col];
                    }
                    kr_ecsw_00 += phi0_freq[d] * kCol_e;
                    kr_full_00 += phi0_freq[d] * kCol_f;
                }
                const omega_ecsw = Math.sqrt(kr_ecsw_00 / mr00);
                const omega_full = Math.sqrt(kr_full_00 / mr00);
                const f_ecsw = omega_ecsw / (2 * Math.PI);
                const f_full = omega_full / (2 * Math.PI);
                const f_ext = this.forceFreq / (2 * Math.PI);
                
                console.log("--- FREQUENCY ANALYSIS ---");
                console.log(`Mr[0][0]: ${mr00.toFixed(4)}`);
                console.log(`Kr (ECSW)[0][0]: ${kr_ecsw_00.toFixed(4)} | Kr (Full)[0][0]: ${kr_full_00.toFixed(4)}`);
                console.log(`ω_n ROM (ECSW): ${omega_ecsw.toFixed(4)} rad/s | ω_n FOM (projected): ${omega_full.toFixed(4)} rad/s`);
                console.log(`f_n ROM (ECSW): ${f_ecsw.toFixed(4)} Hz | f_n FOM (projected): ${f_full.toFixed(4)} Hz`);
                console.log(`Forcing frequency: ω_ext = ${this.forceFreq.toFixed(4)} rad/s | f_ext = ${f_ext.toFixed(4)} Hz`);
                console.log(`Frequency ratio (ω_ext/ω_n): ROM = ${(this.forceFreq / omega_ecsw).toFixed(4)} | FOM = ${(this.forceFreq / omega_full).toFixed(4)}`);
                console.log("==============================================================");
            }
            
            if (this.stepCount === 30) {
                console.log("================= STEP 30 ROM LOCKING DIAGNOSTICS =================");
                console.log("qMapped coordinates:", Array.from(this.qMapped).map(v => v.toFixed(6)));
                console.log("dqMapped coordinates:", Array.from(this.dqMapped).map(v => v.toFixed(6)));
                console.log("d2qMapped coordinates:", Array.from(this.d2qMapped).map(v => v.toFixed(6)));
                
                // Let's recompute/project the matrices here to inspect them
                const nModes = this.Phi.length;
                const KMappedECSW = this.assembleMappedStiffness(mu, r, true);
                const KMappedFull = this.assembleMappedStiffness(mu, r, false);
                const M = this.assembleMassMatrix();
                const Mr = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                const Kr = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                const KrFull = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                const nDofs = M.length;
                for (let rIdx = 0; rIdx < nModes; rIdx++) {
                    const phiR = this.Phi[rIdx];
                    for (let cIdx = 0; cIdx < nModes; cIdx++) {
                        const phiC = this.Phi[cIdx];
                        let mVal = 0, kVal = 0, kFullVal = 0;
                        for (let d = 0; d < nDofs; d++) {
                            mVal += phiR[d] * M[d] * phiC[d];
                            let kCol = 0, kFullCol = 0;
                            for (let col = 0; col < nDofs; col++) {
                                kCol += KMappedECSW[d][col] * phiC[col];
                                kFullCol += KMappedFull[d][col] * phiC[col];
                            }
                            kVal += phiR[d] * kCol;
                            kFullVal += phiR[d] * kFullCol;
                        }
                        Mr[rIdx][cIdx] = mVal;
                        Kr[rIdx][cIdx] = kVal;
                        KrFull[rIdx][cIdx] = kFullVal;
                    }
                }
                const beta = 0.25;
                const factorK = 1.0 + (0.5 * this.betaK) / (beta * this.dt);
                const factorM = 1.0 / (beta * this.dt * this.dt) + (0.5 * this.alphaM) / (beta * this.dt);
                
                console.log("Mr:", Mr.map(r => `[${Array.from(r).map(v => v.toFixed(4)).join(', ')}]`));
                console.log("Kr (ECSW Hyper-reduced):", Kr.map(r => `[${Array.from(r).map(v => v.toFixed(4)).join(', ')}]`));
                console.log("KrFull (Full Unreduced):", KrFull.map(r => `[${Array.from(r).map(v => v.toFixed(4)).join(', ')}]`));
                console.log(`factorK: ${factorK.toFixed(4)} | factorM: ${factorM.toFixed(4)}`);
                
                const K_eff_r = Array.from({length: nModes}, () => new Float64Array(nModes).fill(0));
                for (let i = 0; i < nModes; i++) {
                    for (let j = 0; j < nModes; j++) {
                        K_eff_r[i][j] = Kr[i][j] * factorK + Mr[i][j] * factorM;
                    }
                }
                console.log("K_eff_r Matrix:", K_eff_r.map(r => `[${Array.from(r).map(v => v.toFixed(4)).join(', ')}]`));
                console.log("==============================================================");
            }
        }

        return {
            time: this.time,
            tNaiveAssembly,
            tMappedAssembly,
            uNaive: this.uNaive,
            uMapped: this.uMapped
        };
    }
}

window.MappingSolver = MappingSolver;
