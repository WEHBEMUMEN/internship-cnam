/**
 * Phase 6 / 6a — 3D WebGL view of the Solver3D solution (Three.js).
 * Every vertex of the display mesh is a parametric point (s, t, v) of the patch: it is placed at the patch geometry
 * there (through the notch map on 6a's physical view) and moved by the solver's displacement field; colours are the
 * solver's von Mises stress or displacement magnitude. Replaces the earlier view, which drew a fixed −0.6·x²
 * deflection and a formula for the stress whatever the solver returned.
 */

class Visuals3D {
    constructor(containerId) {
        this.container = document.getElementById(containerId);
        if (!this.container) {
            console.error(`[Visuals3D ERROR] Container #${containerId} not found!`);
            return;
        }

        this.scene = null;
        this.camera = null;
        this.renderer = null;
        this.controls = null;

        // Render Groups
        this.solidGroup = new THREE.Group();
        this.wireframeGroup = new THREE.Group();
        this.ecswGroup = new THREE.Group();
        this.bcGroup = new THREE.Group();

        // Mesh Caches for 60 FPS performance
        this.baseGeometry = null;
        this.baseMaterial = null;
        this.mainMesh = null;
        this.wireMesh = null;
        this.instancedEcswMesh = null;
        this.baseX = null;
        this.baseY = null;
        this.baseZ = null;

        // Animation & FPS Tracker State
        this.isAnimating = false;
        this.animTime = 0.0;
        this.frameCount = 0;
        this.lastFpsTime = performance.now();
        this.currentFps = 60;

        // Clipping Plane
        this.clipPlaneX = new THREE.Plane(new THREE.Vector3(-1, 0, 0), 25.0);

        this.init();
    }

    init() {
        const width = this.container.clientWidth || 800;
        const height = this.container.clientHeight || 500;

        // Scene
        this.scene = new THREE.Scene();
        this.scene.background = new THREE.Color(0x090d1a);

        // Camera
        this.camera = new THREE.PerspectiveCamera(45, width / height, 0.1, 1000);
        this.camera.position.set(16, 12, 20);

        // Renderer
        this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'high-performance' });
        this.renderer.setSize(width, height);
        this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
        this.renderer.localClippingEnabled = true;
        this.container.appendChild(this.renderer.domElement);

        // Controls
        this.controls = new THREE.OrbitControls(this.camera, this.renderer.domElement);
        this.controls.target.set(5, 1, 0);
        this.controls.enableDamping = true;
        this.controls.dampingFactor = 0.05;
        this.controls.update();

        // Lights
        const ambientLight = new THREE.AmbientLight(0xffffff, 0.75);
        const dirLight1 = new THREE.DirectionalLight(0xa78bfa, 0.8);
        dirLight1.position.set(10, 20, 15);
        const dirLight2 = new THREE.DirectionalLight(0x06b6d4, 0.5);
        dirLight2.position.set(-10, -10, -10);

        this.scene.add(ambientLight);
        this.scene.add(dirLight1);
        this.scene.add(dirLight2);

        this.scene.add(this.solidGroup);
        this.scene.add(this.wireframeGroup);
        this.scene.add(this.ecswGroup);
        this.scene.add(this.bcGroup);

        // Grid Floor
        const grid = new THREE.GridHelper(30, 30, 0x8b5cf6, 0x1e293b);
        grid.position.y = -2.0;
        this.scene.add(grid);

        window.addEventListener('resize', () => this.onWindowResize());
        this.animate();
    }

    /**
     * Update UI Colorbar Legend title and max value
     */
    updateColorbarLegend() {
        const titleEl = document.querySelector('.colorbar-title');
        const minEl = document.querySelector('.colorbar-labels span:first-child');
        const maxEl = document.getElementById('lbl-max-stress');
        const mode = this.fieldPlotMode || 'stress';

        if (titleEl) {
            const mag = this.dispScale ? ` · shape ×${this.dispScale.toFixed(0)}` : '';
            titleEl.textContent = (mode === 'displacement' ? 'Displacement Magnitude (mm)' : 'Von Mises Stress (MPa)') + mag;
        }
        if (minEl) {
            minEl.textContent = '0.0';
        }
        if (maxEl) {
            if (mode === 'displacement') {
                const umax = (this.currentSolver && this.currentSolver.maxDisplacement) || 0;
                maxEl.textContent = `${umax.toFixed(3)} mm`;
            } else {
                const maxStress = (this.currentSolver && this.currentSolver.peakStress) || 185.0;
                maxEl.textContent = `${maxStress.toFixed(1)} MPa`;
            }
        }
    }

    onWindowResize() {
        if (!this.container) return;
        const width = this.container.clientWidth;
        const height = this.container.clientHeight;
        this.camera.aspect = width / height;
        this.camera.updateProjectionMatrix();
        this.renderer.setSize(width, height);
    }

    animate() {
        requestAnimationFrame(() => this.animate());

        // Real-Time FPS Measurement
        this.frameCount++;
        const now = performance.now();
        if (now - this.lastFpsTime >= 500) {
            this.currentFps = Math.round((this.frameCount * 1000) / (now - this.lastFpsTime));
            this.frameCount = 0;
            this.lastFpsTime = now;

            const fpsEl = document.getElementById('metric-fps');
            if (fpsEl) fpsEl.textContent = `${this.currentFps} FPS`;
        }

        // Fast In-Place Animation Update with Real-Time Dynamic Solver Comparison
        if (this.isAnimating && this.currentSolver) {
            this.animTime += 0.04;
            
            // the static solution is played back as a sin(t) oscillation; nothing is re-solved per frame
            this.updateDeformationInPlace(Math.sin(this.animTime));
        }

        this.controls.update();
        this.renderer.render(this.scene, this.camera);
    }

    /**
     * Map Von Mises / Bending Stress or Displacement value to RGB color (matches 2D IGA piecewise colormap)
     */
    getStressColor(val, minVal = 0.0, maxVal = 185.0) {
        let pct = (val - minVal) / ((maxVal - minVal) || 1.0);
        pct = Math.max(0.0, Math.min(1.0, pct));

        let r = 0, g = 0, b = 0;
        if (pct < 0.33) {
            const t = pct / 0.33;
            r = 0;
            g = Math.round(180 * t);
            b = Math.round(180 + 75 * t);
        } else if (pct < 0.66) {
            const t = (pct - 0.33) / 0.33;
            r = Math.round(139 * t);
            g = Math.round(180 - 100 * t);
            b = Math.round(255 - 50 * t);
        } else {
            const t = (pct - 0.66) / 0.34;
            r = Math.round(139 + 116 * t);
            g = Math.round(80 - 60 * t);
            b = Math.round(205 - 180 * t);
        }

        return new THREE.Color(r / 255.0, g / 255.0, b / 255.0);
    }

    /**
     * Fast Buffer Position & Dynamic Stress/Displacement Color Updates for 60 FPS Smooth Deformation with 3D Pullback Mapping
     */
    updateDeformationInPlace(timePhase = 1.0) {
        if (!this.mainMesh || !this.vertexField) return;
        const posAttr = this.baseGeometry.attributes.position, colorAttr = this.baseGeometry.attributes.color;
        const mode = this.fieldPlotMode || 'stress', solver = this.currentSolver;
        const amp = this.dispScale * timePhase, level = Math.abs(timePhase);
        const peakS = (solver && solver.peakStress) || 1, peakU = (solver && solver.maxDisplacement) || 1;
        const showPhysical = solver && solver.domainRepresentation !== 'reference';
        const F = this.vertexField;
        for (let idx = 0; idx < F.count; idx++) {
            const b = showPhysical ? F.phys : F.ref;
            posAttr.setXYZ(idx, b[3 * idx] + amp * F.u[3 * idx] - this.offset[0], b[3 * idx + 1] + amp * F.u[3 * idx + 1] - this.offset[1], b[3 * idx + 2] + amp * F.u[3 * idx + 2] - this.offset[2]);
            if (colorAttr) {
                const c = mode === 'displacement'
                    ? this.getStressColor(level * Math.hypot(F.u[3 * idx], F.u[3 * idx + 1], F.u[3 * idx + 2]), 0, peakU)
                    : this.getStressColor(level * F.vm[idx], 0, peakS);
                colorAttr.setXYZ(idx, c.r, c.g, c.b);
            }
        }
        posAttr.needsUpdate = true;
        if (colorAttr) colorAttr.needsUpdate = true;
        this.baseGeometry.computeVertexNormals();

        if (this.instancedEcswMesh && this.ecswField) {
            const dummy = new THREE.Object3D(), E = this.ecswField;
            for (let e = 0; e < E.count; e++) {
                const b = showPhysical ? E.phys : E.ref;
                dummy.position.set(b[3 * e] + amp * E.u[3 * e] - this.offset[0], b[3 * e + 1] + amp * E.u[3 * e + 1] - this.offset[1], b[3 * e + 2] + amp * E.u[3 * e + 2] - this.offset[2]);
                dummy.updateMatrix();
                this.instancedEcswMesh.setMatrixAt(e, dummy.matrix);
            }
            this.instancedEcswMesh.instanceMatrix.needsUpdate = true;
        }
        this.updateColorbarLegend();
    }

    /** Patch geometry (reference and physical) and the solver's field at a list of parametric points. */
    _sampleField(solver, params) {
        const n = params.length, ref = new Float32Array(3 * n), phys = new Float32Array(3 * n), u = new Float32Array(3 * n), vm = new Float32Array(n);
        params.forEach(([s, t, v], i) => {
            const g = solver.geometryAt(s, t, v), f = solver.fieldAt(s, t, v);
            for (let m = 0; m < 3; m++) { ref[3 * i + m] = g.reference[m]; phys[3 * i + m] = g.physical[m]; u[3 * i + m] = f.u[m]; }
            vm[i] = f.vonMises;
        });
        return { count: n, ref, phys, u, vm };
    }

    /**
     * Build 3D Mesh and Instanced ECSW Elements
     */
    updateMesh(solver, options = {}) {
        if (!solver || !solver.patch) return;
        this.currentSolver = solver;
        this.currentOptions = options;

        // Clear scene groups
        while(this.solidGroup.children.length > 0) this.solidGroup.remove(this.solidGroup.children[0]);
        while(this.wireframeGroup.children.length > 0) this.wireframeGroup.remove(this.wireframeGroup.children[0]);
        while(this.ecswGroup.children.length > 0) this.ecswGroup.remove(this.ecswGroup.children[0]);
        while(this.bcGroup.children.length > 0) this.bcGroup.remove(this.bcGroup.children[0]);

        const { patch, ecswElements } = solver;
        const { nU, nV, nW } = patch;
        // the display mesh is a unit box scaled to these sizes; vertex positions come from the patch geometry
        const dimL = patch.dimensions?.L || 10.0;
        const dimH = patch.dimensions?.H || 2.0;
        const dimW = patch.dimensions?.W || 2.0;
        this.currentDimL = dimL;

        // 1. Clamping Boundary lock cones
        this.renderClampingBCs(patch, dimH, dimW);

        // 2. Main 3D Solid Geometry
        this.baseGeometry = new THREE.BoxGeometry(dimL, dimH, dimW, nU - 1, nV - 1, nW - 1);
        const posAttr = this.baseGeometry.attributes.position;
        const count = posAttr.count;


        // vertex (x, y, z) of the box → parametric (s, t, v) ∈ [0, 1]³
        const params = [];
        for (let idx = 0; idx < count; idx++) params.push([posAttr.getX(idx) / dimL + 0.5, posAttr.getY(idx) / dimH + 0.5, posAttr.getZ(idx) / dimW + 0.5]);
        this.vertexField = this._sampleField(solver, params);
        this.offset = [dimL / 2.0, dimH / 2.0, 0];
        // display magnification: the largest displacement is drawn as 8% of the longest side
        const umax = solver.maxDisplacement || 0;
        this.dispScale = umax > 0 ? 0.08 * Math.max(dimL, dimH, dimW) / umax : 1;
        const colors = new Float32Array(count * 3);
        this.baseGeometry.setAttribute('color', new THREE.BufferAttribute(colors, 3));
        this.baseGeometry.computeVertexNormals();

        this.baseMaterial = new THREE.MeshPhongMaterial({
            vertexColors: true,
            shininess: 90,
            transparent: true,
            opacity: 0.8, // 80% Body Opacity
            clippingPlanes: [this.clipPlaneX],
            side: THREE.DoubleSide
        });

        this.mainMesh = new THREE.Mesh(this.baseGeometry, this.baseMaterial);
        this.mainMesh.position.set(dimL / 2.0, dimH / 2.0, 0);
        this.solidGroup.add(this.mainMesh);

        // Wireframe
        if (options.showWireframe !== false) {
            const wireGeo = new THREE.WireframeGeometry(this.baseGeometry);
            const wireMat = new THREE.LineBasicMaterial({ color: 0xc084fc, transparent: true, opacity: 0.35 });
            this.wireMesh = new THREE.LineSegments(wireGeo, wireMat);
            this.wireMesh.position.copy(this.mainMesh.position);
            this.wireframeGroup.add(this.wireMesh);
        }

        // 3. High-Performance InstancedMesh for Emerald Green ECSW Elements (1 Draw Call for all elements!)
        if (options.showEcswHighlight && ecswElements && ecswElements.length > 0) {
            this.renderInstancedGreenECSWElements(solver, dimL, dimH, dimW);
        }

        this.updateDeformationInPlace(1.0);
    }

    /**
     * Render 100s of ECSW Elements using a single THREE.InstancedMesh (60 FPS Speed)
     */
    renderInstancedGreenECSWElements(solver, dimL, dimH, dimW) {
        const { patch, ecswElements } = solver;
        const nu = patch.elementsU || (patch.nU - patch.p);
        const nv = patch.elementsV || (patch.nV - patch.q);
        const nw = patch.elementsW || (patch.nW - patch.r);

        const dx = dimL / nu;
        const dy = dimH / nv;
        const dz = dimW / nw;

        const boxGeo = new THREE.BoxGeometry(dx * 1.02, dy * 1.02, dz * 1.02);
        const greenMat = new THREE.MeshPhongMaterial({
            color: 0x10b981, // Vibrant Emerald Green
            shininess: 100,
            transparent: true,
            opacity: 0.9
        });

        const count = ecswElements.length;
        this.instancedEcswMesh = new THREE.InstancedMesh(boxGeo, greenMat, count);
        this.instancedEcswMesh.position.set(dimL / 2.0, dimH / 2.0, 0);
        const params = ecswElements.map(elIdx => [((elIdx % nu) + 0.5) / nu, ((Math.floor(elIdx / nu) % nv) + 0.5) / nv, (Math.floor(elIdx / (nu * nv)) + 0.5) / nw]);
        this.ecswField = this._sampleField(solver, params);
        this.instancedEcswMesh.instanceMatrix.needsUpdate = true;
        this.ecswGroup.add(this.instancedEcswMesh);
    }

    /**
     * Render Red Anchor Cones for Clamped Edge (x=0)
     */
    renderClampingBCs(patch, dimH, dimW) {
        const coneGeo = new THREE.ConeGeometry(0.2, 0.5, 6);
        const coneMat = new THREE.MeshPhongMaterial({ color: 0xef4444, shininess: 100 });

        const nV = patch.nV;
        const nW = patch.nW;

        for (let j = 0; j < nV; j++) {
            for (let k = 0; k < nW; k++) {
                const y = (j / (nV - 1)) * dimH;
                const z = (k / (nW - 1) - 0.5) * dimW;

                const cone = new THREE.Mesh(coneGeo, coneMat);
                cone.position.set(-0.35, y, z);
                cone.rotation.z = -Math.PI / 2;
                this.bcGroup.add(cone);
            }
        }
    }

    setClippingX(percent) {
        const maxX = 25.0;
        this.clipPlaneX.constant = (percent / 100.0) * maxX;
    }

    resetCamera() {
        this.camera.position.set(16, 12, 20);
        this.controls.target.set(5, 1, 0);
        this.controls.update();
    }
}

if (typeof window !== 'undefined') {
    window.Visuals3D = Visuals3D;
}
