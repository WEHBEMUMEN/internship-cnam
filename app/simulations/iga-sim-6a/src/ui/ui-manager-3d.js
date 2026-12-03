/**
 * Phase 6a - 3D UI Manager with Comprehensive Console Debugging
 * Binds control panel sliders, dropdowns, buttons, and switches to the 3D Solver and WebGL Visualizer
 */

class UIManager3D {
    constructor() {
        console.group('%c[Phase 6a UI] Initializing 3D Reference-Mapped ECSW Lab...', 'color: #8b5cf6; font-weight: bold; font-size: 1.1rem;');
        this.patch = null;
        this.solver = null;
        this.visuals = null;

        try {
            this.init();
            console.log('%c[Phase 6a UI] Initialized successfully!', 'color: #10b981; font-weight: bold;');
        } catch (err) {
            console.error('[Phase 6a UI ERROR] Failed during initialization:', err);
        }
        console.groupEnd();
    }

    init() {
        // 1. Initialize Visuals Viewport
        console.log('[Phase 6a UI] Creating Visuals3D WebGL renderer...');
        this.visuals = new window.Visuals3D('canvas-3d');

        // 2. Build Initial 3D Geometry & Solver
        this.rebuildGeometry();

        // 3. Attach Event Listeners
        this.bindEvents();

        // 4. Perform Initial Solve & Render
        this.runSolve();
    }

    rebuildGeometry() {
        const type = document.getElementById('select-geometry')?.value || 'cantilever';
        const nu = parseInt(document.getElementById('slider-nu')?.value || 8);
        const nv = parseInt(document.getElementById('slider-nv')?.value || 4);
        const nw = parseInt(document.getElementById('slider-nw')?.value || 4);

        console.log(`[Phase 6a UI] Rebuilding 3D Geometry: ${type} (${nu}x${nv}x${nw} elements)...`);

        if (type === 'arch') {
            this.patch = window.GeometryFactory3D.createCurvedArch(nu, nv, nw);
        } else if (type === 'cylinder') {
            this.patch = window.GeometryFactory3D.createHollowCylinder(nu, nv, nw);
        } else {
            this.patch = window.GeometryFactory3D.createCantileverBeam(nu, nv, nw);
        }

        console.log(`[Phase 6a UI] Patch created with ${this.patch.controlPoints.length * this.patch.controlPoints[0].length * this.patch.controlPoints[0][0].length} control points.`);

        this.solver = new window.Solver3D(this.patch, { notch: true });
        // start from the notch the sliders show
        const mu0 = parseFloat(document.getElementById('slider-mu')?.value), r0 = parseFloat(document.getElementById('slider-r')?.value);
        if (Number.isFinite(mu0)) this.solver.mu = mu0;
        if (Number.isFinite(r0)) this.solver.r = r0;
    }

    bindEvents() {
        console.log('[Phase 6a UI] Binding event listeners to DOM controls...');

        // Geometry Select
        document.getElementById('select-geometry')?.addEventListener('change', (e) => {
            console.log(`[Phase 6a UI Event] Geometry changed to ${e.target.value}`);
            this.rebuildGeometry();
            this.runSolve();
        });

        // Refinement Preset Selector
        document.getElementById('select-refinement-preset')?.addEventListener('change', (e) => {
            const val = e.target.value;
            console.log(`[Phase 6a UI Event] Refinement preset selected: ${val}`);

            let nu = 20, nv = 5, nw = 5;
            if (val === 'coarse') { nu = 6; nv = 3; nw = 3; }
            else if (val === 'medium') { nu = 20; nv = 5; nw = 5; }   // 20 along the length: the notch is ~0.4 wide, 10 elements lock
            else if (val === 'fine') { nu = 16; nv = 8; nw = 8; }
            else if (val === 'ultra') { nu = 20; nv = 10; nw = 10; }

            if (val !== 'custom') {
                const sNu = document.getElementById('slider-nu');
                const sNv = document.getElementById('slider-nv');
                const sNw = document.getElementById('slider-nw');
                
                if (sNu) { sNu.value = nu; document.getElementById('val-nu').textContent = nu; }
                if (sNv) { sNv.value = nv; document.getElementById('val-nv').textContent = nv; }
                if (sNw) { sNw.value = nw; document.getElementById('val-nw').textContent = nw; }

                this.rebuildGeometry();
                this.runSolve();
            }
        });

        // Domain Representation View Toggle
        document.getElementById('select-domain-view')?.addEventListener('change', (e) => {
            console.log(`[Phase 6a UI Event] Domain View changed to ${e.target.value}`);
            if (this.solver) {
                this.solver.domainRepresentation = e.target.value;
                this.updateRender();
            }
        });

        // Notch Position (mu) Slider
        const muSlider = document.getElementById('slider-mu');
        const muVal = document.getElementById('val-mu');
        muSlider?.addEventListener('input', (e) => {
            const val = parseFloat(e.target.value);
            if (muVal) muVal.textContent = `${val.toFixed(1)} m`;
            console.log(`[Phase 6a UI Event] Notch position mu updated to ${val}`);
            if (this.solver) {
                this.solver.mu = val;
                this.runSolve();
            }
        });

        // Notch Depth (r) Slider
        const rSlider = document.getElementById('slider-r');
        const rVal = document.getElementById('val-r');
        rSlider?.addEventListener('input', (e) => {
            const val = parseFloat(e.target.value);
            if (rVal) rVal.textContent = `${val.toFixed(2)} m`;
            console.log(`[Phase 6a UI Event] Notch depth r updated to ${val}`);
            if (this.solver) {
                this.solver.r = val;
                this.runSolve();
            }
        });

        // Subdivisions Sliders
        ['nu', 'nv', 'nw'].forEach(param => {
            const slider = document.getElementById(`slider-${param}`);
            const valDisplay = document.getElementById(`val-${param}`);
            slider?.addEventListener('input', (e) => {
                if (valDisplay) valDisplay.textContent = e.target.value;
                const presetSelect = document.getElementById('select-refinement-preset');
                if (presetSelect) presetSelect.value = 'custom';

                console.log(`[Phase 6a UI Event] ${param} slider updated to ${e.target.value}`);
                this.rebuildGeometry();
                this.runSolve();
            });
        });

        // POD Modes Slider
        const podSlider = document.getElementById('slider-pod-modes');
        const podVal = document.getElementById('val-pod-modes');
        podSlider?.addEventListener('input', (e) => {
            if (podVal) podVal.textContent = e.target.value;
            console.log(`[Phase 6a UI Event] POD Modes (k) updated to ${e.target.value}`);
            if (this.solver) {
                this.solver.podModes = parseInt(e.target.value);
                this.runSolve();
            }
        });

        // Solver Mode Select
        document.getElementById('select-solver-mode')?.addEventListener('change', (e) => {
            console.log(`[Phase 6a UI Event] Solver Mode changed to ${e.target.value}`);
            if (this.solver) {
                this.solver.solverMode = e.target.value;
                this.runSolve();
            }
        });

        // Field Plot Select (Stress vs Displacement)
        document.getElementById('select-field-plot')?.addEventListener('change', (e) => {
            console.log(`[Phase 6a UI Event] Field Plot changed to ${e.target.value}`);
            if (this.visuals) {
                this.visuals.fieldPlotMode = e.target.value;
                this.visuals.updateDeformationInPlace(1.0);
                this.visuals.updateColorbarLegend();
            }
        });

        // X-Slice Slider
        const sliceSlider = document.getElementById('slider-slice-x');
        const sliceVal = document.getElementById('val-slice-x');
        sliceSlider?.addEventListener('input', (e) => {
            const pct = e.target.value;
            if (sliceVal) sliceVal.textContent = `${pct}%`;
            console.log(`[Phase 6a UI Event] X-Slice updated to ${pct}%`);
            this.visuals.setClippingX(parseFloat(pct));
        });

        // Toggles
        document.getElementById('chk-wireframe')?.addEventListener('change', (e) => {
            console.log(`[Phase 6a UI Event] Wireframe toggle: ${e.target.checked}`);
            this.updateRender();
        });
        
        document.getElementById('chk-ecsw-highlight')?.addEventListener('change', (e) => {
            console.log(`[Phase 6a UI Event] ECSW Highlight toggle: ${e.target.checked}`);
            this.updateRender();
        });

        // Play and Reset Buttons
        const btnPlay = document.getElementById('btn-play');
        btnPlay?.addEventListener('click', () => {
            if (this.visuals) {
                this.visuals.isAnimating = !this.visuals.isAnimating;
                if (this.visuals.isAnimating) {
                    btnPlay.innerHTML = '<i class="fa-solid fa-pause"></i> Pause';
                    console.log('[Phase 6a UI Event] Dynamic 3D Animation Started');
                } else {
                    btnPlay.innerHTML = '<i class="fa-solid fa-play"></i> Solve 3D';
                    console.log('[Phase 6a UI Event] Dynamic 3D Animation Paused');
                }
            }
            this.runSolve();
        });
        
        document.getElementById('btn-reset')?.addEventListener('click', () => {
            console.log('[Phase 6a UI Event] Reset Camera view triggered');
            if (this.visuals) {
                this.visuals.isAnimating = false;
                if (btnPlay) btnPlay.innerHTML = '<i class="fa-solid fa-play"></i> Solve 3D';
                this.visuals.resetCamera();
            }
        });
    }

    runSolve() {
        if (!this.solver) {
            console.error('[Phase 6a UI ERROR] Solver instance is null!');
            return;
        }

        console.log('[Phase 6a UI] Running 3D Solver...');
        const results = this.solver.solve();

        console.log('[Phase 6a UI] Solve completed:', results);

        // Update HUD Metrics
        document.getElementById('metric-dofs').textContent = results.nDofs.toLocaleString();
        document.getElementById('metric-ecsw-elements').textContent = `${results.activeEcswElements} / ${results.nElements} (${((results.activeEcswElements / results.nElements) * 100).toFixed(1)}%)`;
        document.getElementById('metric-solve-time').textContent = `${results.solveTimeMs.toFixed(1)} ms`;
        
        // measured: full-model solve time (from training) over this solve's time
        const speedupVal = results.speedup;

        document.getElementById('metric-speedup').textContent = `${speedupVal.toFixed(1)}x`;

        this.updateRender();
    }

    updateRender() {
        const showWireframe = document.getElementById('chk-wireframe')?.checked !== false;
        const showEcswHighlight = document.getElementById('chk-ecsw-highlight')?.checked !== false;

        console.log(`[Phase 6a UI] Updating WebGL Render (Wireframe: ${showWireframe}, ECSW Highlight: ${showEcswHighlight})...`);

        this.visuals.updateMesh(this.solver, {
            showWireframe,
            showEcswHighlight
        });
    }
}

// Instantiate on DOM Load
window.addEventListener('DOMContentLoaded', () => {
    console.log('%c[Phase 6a] DOM Loaded. Spawning UIManager3D...', 'color: #3b82f6; font-weight: bold;');
    window.uiManager = new UIManager3D();
});
