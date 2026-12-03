/**
 * Phase 4.1 Application Core — Online ROM Simulator
 * Consumes the JSON package from Phase 4.1a for real-time hyper-reduced dynamics.
 */

class OnlineSimulator {
    constructor() {
        this.patch = null;
        this.engine = new window.NURBS2D();
        this.fom = new window.IGANonlinearSolver(this.engine);
        this.viz = null;
        
        this.rom = {
            phi: null, // mlMatrix.Matrix
            phiT: null,
            weights: null, // Map of elemIdx -> weight
            indices: null, // Array of elemIdx
            q: null,       // Reduced coords (mlMatrix.Matrix [k x 1])
            u: null        // Full reconstructed disp
        };

        this.isRunning = false;
        this.t = 0;
        this.dt = 0.01;
        this.mag = 400;

        this.init();
    }

    async init() {
        // Initial dummy patch (clamped cantilever)
        this.patch = window.NURBSPresets.generateCantilever();
        this.viz = new TransientVisuals(this);
        this.initCharts();
    }

    initCharts() {
        const ctxTrace = document.getElementById('chart-trace').getContext('2d');
        this.traceChart = new Chart(ctxTrace, {
            type: 'line',
            data: { labels: [], datasets: [{ label: 'Tip Displacement (mm)', data: [], borderColor: '#10b981', backgroundColor: 'rgba(16,185,129,0.1)', fill: true, tension: 0.4, borderWidth: 2, pointRadius: 0 }] },
            options: { 
                responsive: true, 
                maintainAspectRatio: false, 
                plugins: { legend: { display: false } },
                scales: { 
                    x: { display: true, title: { display: true, text: 'Time (s)', color: '#94a3b8' }, grid: { color: 'rgba(255,255,255,0.05)' } }, 
                    y: { display: true, title: { display: true, text: 'Disp (mm)', color: '#94a3b8' }, grid: { color: 'rgba(255,255,255,0.05)' } } 
                }
            }
        });
    }

    async loadPackage(data) {
        const { Matrix } = window.mlMatrix;
        
        // 1. Reconstruct Basis
        this.rom.phi = new Matrix(data.phi);
        this.rom.phiT = this.rom.phi.transpose();
        this.rom.k = data.k;
        this.rom.q = new Matrix(this.rom.k, 1);
        
        // 2. Setup ECSW
        this.rom.weights = data.ecsw.weights;
        this.rom.indices = data.ecsw.indices;
        
        // 3. Initialize Mesh State
        this.patch = window.NURBSPresets.generateCantilever();
        window.RefineUtils.apply(this.engine, this.patch, { h: data.mesh.h, p: data.mesh.p });

        // 4. Pre-extract Local Basis Matrices (Optimization)
        // Must happen AFTER refinement to ensure activeDofs match the ROM basis
        this.rom.localPhis = this.rom.indices.map(elemIdx => {
            const activeDofs = this.getElementDofs(this.patch, elemIdx);
            const nLocal = activeDofs.length;
            const Phi_e = new Matrix(nLocal, this.rom.k);
            for (let r = 0; r < nLocal; r++) {
                for (let c = 0; c < this.rom.k; c++) {
                    Phi_e.set(r, c, this.rom.phi.get(activeDofs[r], c));
                }
            }
            return { Phi_e, Phi_eT: Phi_e.transpose(), activeDofs };
        });

        this.Kp_red_mat = data.ecsw.Kp_red ? new Matrix(data.ecsw.Kp_red) : null;

        // Reduced mass and damping from 4.1a (Φᵀ M Φ and α Φᵀ M Φ). Without them the step falls back to quasi-static.
        const rm = data.reducedMatrices || {};
        this.rom.Mr = rm.M_r ? rm.M_r.map(r => Float64Array.from(r)) : null;
        this.rom.Cr = rm.C_r ? rm.C_r.map(r => Float64Array.from(r)) : null;
        this.rom.v = new Float64Array(this.rom.k);
        this.rom.a = new Float64Array(this.rom.k);
        
        this.rom.u = new Float64Array(this.rom.phi.rows);
        this.viz.updateMesh(this.rom.u, 0);

        // Update UI
        document.getElementById('import-status').innerText = `✅ ROM Loaded (k=${this.rom.k}, ${this.rom.indices.length} Sparse Elements)`;
        document.getElementById('btn-run').disabled = false;
        document.getElementById('dofs-val').innerText = this.rom.phi.rows;
        document.getElementById('sampled-val').innerText = data.snapshots;
        document.getElementById('energy-val').innerText = (data.pod_energy * 100).toFixed(2) + "%";
        document.getElementById('sparse-val').innerText = this.rom.indices.length;

        // Initialize trace at zero
        this.traceChart.data.labels = ["0.00"];
        this.traceChart.data.datasets[0].data = [0];
        this.traceChart.update();
    }

    async toggle() {
        this.isRunning = !this.isRunning;
        const btn = document.getElementById('btn-run');
        btn.innerHTML = this.isRunning ? '<i class="fa-solid fa-pause"></i> Pause Online ROM' : '<i class="fa-solid fa-play"></i> Start Online ROM';
        if (this.isRunning) this.run();
    }

    async run() {
        // one loop at a time (see 4.0), and a failing step stops the run visibly
        const token = this._runToken = (this._runToken || 0) + 1;
        while (this.isRunning && this._runToken === token) {
            const tStart = performance.now();
            let iters;
            try { iters = this.solveStep(this.t); }
            catch (err) {
                console.error('[Online ROM stopped] a time step failed:', err);
                this.isRunning = false;
                const btn = document.getElementById('btn-run');
                if (btn) btn.innerHTML = '<i class="fa-solid fa-play"></i> Start Online ROM';
                return;
            }
            const tEnd = performance.now();

            this.t += this.dt;
            
            this.viz.updateMesh(this.rom.u, this.t);
            this.updateTrace(this.t, this.rom.u[this.rom.u.length - 1]);
            this.updateLiveStats(this.t, this.rom.u[this.rom.u.length - 1], tEnd - tStart, iters);
            
            await new Promise(r => requestAnimationFrame(r));
        }
    }

    updateLiveStats(t, tipDisp, latency, iters) {
        document.getElementById('curr-time').innerText = t.toFixed(3) + 's';
        document.getElementById('tip-disp').innerText = (tipDisp * 1000).toFixed(2) + 'mm';
        document.getElementById('latency-val').innerText = latency.toFixed(2) + 'ms';
        document.getElementById('iters-val').innerText = iters;
    }

    /**
     * Hyper-reduced transient step (ECSW + Newmark average acceleration, β = 1/4, γ = 1/2) in reduced coordinates:
     *   M_r q̈ + C_r q̇ + Σ_e w_e Φ_eᵀ f_e(Φ q) = Φᵀ f_ext(t)
     * the same scheme as the full DynamicsSolver. The previous version solved only f_red(q) = f_ext_red, a
     * quasi-static answer that jumped to the static deflection in the first step and never oscillated.
     */
    solveStep(t = 0) {
        const k = this.rom.k, dt = this.dt;
        const F0 = parseFloat(document.getElementById('input-fy').value);
        const forceType = document.getElementById('input-force-type').value;

        let mag = 0;
        if (forceType === 'step') mag = F0;
        else if (forceType === 'impulse') mag = (t < 0.05) ? F0 : 0;
        else if (forceType === 'harmonic') mag = F0 * Math.sin(2 * Math.PI * 2 * t);

        // f_ext_red = Φᵀ f_ext (vertical load spread over the free end, as in 4.1a)
        const nU = this.patch.controlPoints.length, nV = this.patch.controlPoints[0].length;
        const qDeg = this.patch.q, V = this.patch.V, phi = this.rom.phi;
        const f_ext_red = new Float64Array(k);
        for (let j = 0; j < nV; j++) {
            const dof = ((nU - 1) * nV + j) * 2 + 1, f = -mag * (V[j + qDeg + 1] - V[j]) / (qDeg + 1);
            for (let c = 0; c < k; c++) f_ext_red[c] += phi.get(dof, c) * f;
        }

        const dynamic = !!this.rom.Mr;
        const beta = 0.25, gamma = 0.5;
        const a0 = 1 / (beta * dt * dt), a1 = gamma / (beta * dt), a2 = 1 / (beta * dt), a3 = 1 / (2 * beta) - 1;
        const qn = Float64Array.from(this.rom.q.to1DArray()), vn = this.rom.v, an = this.rom.a;
        const q = Float64Array.from(qn);
        const kin = (qq) => {   // Newmark acceleration and velocity for a trial q_{n+1}
            const a = new Float64Array(k), v = new Float64Array(k);
            for (let i = 0; i < k; i++) {
                a[i] = a0 * (qq[i] - qn[i]) - a2 * vn[i] - a3 * an[i];
                v[i] = vn[i] + (1 - gamma) * dt * an[i] + gamma * dt * a[i];
            }
            return { a, v };
        };

        const maxIters = 10;
        let iters = maxIters;
        for (let iter = 0; iter < maxIters; iter++) {
            const u_full = new Float64Array(phi.rows);
            for (let d = 0; d < phi.rows; d++) { let s = 0; for (let c = 0; c < k; c++) s += phi.get(d, c) * q[c]; u_full[d] = s; }

            // ECSW element loop: reduced internal force and tangent
            const f_int = new Float64Array(k), Kt = Array.from({ length: k }, () => new Float64Array(k));
            this.rom.localPhis.forEach((local, n) => {
                const w = this.rom.weights[n];
                const { f_e, k_e } = this.fom.calculateElementContribution(this.patch, u_full, this.rom.indices[n]);
                const P = local.Phi_e, nl = f_e.length;
                const KP = Array.from({ length: nl }, () => new Float64Array(k));   // k_e Φ_e
                for (let r = 0; r < nl; r++) for (let s = 0; s < nl; s++) { const kv = k_e[r][s]; if (kv) for (let c = 0; c < k; c++) KP[r][c] += kv * P.get(s, c); }
                for (let r = 0; r < nl; r++) {
                    for (let i = 0; i < k; i++) {
                        const pri = w * P.get(r, i);
                        if (!pri) continue;
                        f_int[i] += pri * f_e[r];
                        for (let c = 0; c < k; c++) Kt[i][c] += pri * KP[r][c];
                    }
                }
            });
            if (this.Kp_red_mat) {
                for (let i = 0; i < k; i++) for (let c = 0; c < k; c++) { const kp = this.Kp_red_mat.get(i, c); f_int[i] += kp * q[c]; Kt[i][c] += kp; }
            }

            // residual R = f_ext − M a − C v − f_int and effective tangent K_t + a0 M + a1 C
            const R = new Float64Array(k), Keff = Kt.map(r => Array.from(r));
            const { a, v } = kin(q);
            for (let i = 0; i < k; i++) {
                let inertia = 0;
                if (dynamic) for (let c = 0; c < k; c++) {
                    const m = this.rom.Mr[i][c], cc = this.rom.Cr ? this.rom.Cr[i][c] : 0;
                    inertia += m * a[c] + cc * v[c];
                    Keff[i][c] += a0 * m + a1 * cc;
                }
                R[i] = f_ext_red[i] - inertia - f_int[i];
            }

            const dq = this.fom.gaussianElimination(Keff, Array.from(R));
            let dn = 0, qnorm = 0;
            for (let i = 0; i < k; i++) { q[i] += dq[i]; dn += dq[i] * dq[i]; qnorm += q[i] * q[i]; }
            if (Math.sqrt(dn) <= 1e-8 * Math.max(Math.sqrt(qnorm), 1e-12)) { iters = iter + 1; break; }
        }

        // accept the step: state from the final q
        const { a, v } = kin(q);
        if (dynamic) { this.rom.a = a; this.rom.v = v; }
        for (let i = 0; i < k; i++) this.rom.q.set(i, 0, q[i]);
        const u = new Float64Array(phi.rows);
        for (let d = 0; d < phi.rows; d++) { let s = 0; for (let c = 0; c < k; c++) s += phi.get(d, c) * q[c]; u[d] = s; }
        this.rom.u = u;
        return iters;
    }

    /**
     * Helper to get global DOFs associated with a specific element.
     */
    getElementDofs(patch, elemIdx) {
        const { U, V } = patch;
        const uniqueU = [...new Set(U)], uniqueV = [...new Set(V)];
        const nSpanV = uniqueV.length - 1;
        const iSpan = Math.floor(elemIdx / nSpanV);
        const jSpan = elemIdx % nSpanV;
        
        const uMid = (uniqueU[iSpan] + uniqueU[iSpan+1]) / 2;
        const vMid = (uniqueV[jSpan] + uniqueV[jSpan+1]) / 2;
        
        const derivCenter = this.engine.getSurfaceDerivatives(patch, uMid, vMid);
        const { activeIndices } = this.fom.getBParametric(patch, uMid, vMid, derivCenter);
        
        const nLocalBasis = activeIndices.length;
        const globalDofMap = new Uint32Array(nLocalBasis * 2);
        for(let i=0; i<nLocalBasis; i++) {
            globalDofMap[i*2] = activeIndices[i] * 2;
            globalDofMap[i*2+1] = activeIndices[i] * 2 + 1;
        }
        return globalDofMap;
    }

    updateTrace(t, disp) {
        this.traceChart.data.labels.push(t.toFixed(2));
        this.traceChart.data.datasets[0].data.push(disp * 1000);
        if (this.traceChart.data.labels.length > 50) {
            this.traceChart.data.labels.shift();
            this.traceChart.data.datasets[0].data.shift();
        }
        this.traceChart.update('none');
    }

    reset() {
        this.isRunning = false;
        this.t = 0;
        if (this.rom.u) this.rom.u.fill(0);
        if (this.rom.q) this.rom.q.fill(0);
        if (this.rom.v) this.rom.v.fill(0);
        if (this.rom.a) this.rom.a.fill(0);
        this.viz.updateMesh(this.rom.u || new Float64Array(0), 0);
        this.traceChart.data.labels = ["0.00"];
        this.traceChart.data.datasets[0].data = [0];
        this.traceChart.update();
    }
}

window.app = new OnlineSimulator();

