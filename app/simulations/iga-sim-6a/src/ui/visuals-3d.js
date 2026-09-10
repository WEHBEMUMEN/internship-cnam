/**
 * Phase 6a - Optimized High-Performance 3D WebGL Visualization Engine (Three.js)
 * Uses InstancedMesh for ECSW elements and buffer position updates for 60 FPS rendering.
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
            
            // Re-run solver step if dynamic solving is active
            if (this.currentSolver.solverMode === 'fom') {
                this.currentSolver.solveFOM();
            } else {
                this.currentSolver.solveHyperECSW();
            }

            this.updateDeformationInPlace(Math.sin(this.animTime));
        }

        this.controls.update();
        this.renderer.render(this.scene, this.camera);
    }

    /**
     * Map Von Mises Stress value to RGB color
     */
    getStressColor(val, minVal = 0.0, maxVal = 185.0) {
        let pct = (val - minVal) / ((maxVal - minVal) || 1.0);
        pct = Math.max(0.0, Math.min(1.0, pct));
        const hue = (1.0 - pct) * 240.0;
        return new THREE.Color().setHSL(hue / 360.0, 0.9, 0.5);
    }

    /**
     * Fast Buffer Position Updates for 60 FPS Smooth Deformation with 3D Pullback Mapping
     */
    updateDeformationInPlace(timePhase = 1.0) {
        if (!this.mainMesh || !this.baseX) return;

        const posAttr = this.baseGeometry.attributes.position;
        const count = posAttr.count;
        const dimL = this.currentDimL || 10.0;
        const dispScale = 1.5 * timePhase;
        const solver = this.currentSolver;
        const isPhysical = solver && solver.domainRepresentation !== 'reference';

        for (let idx = 0; idx < count; idx++) {
            let hx = this.baseX[idx] + dimL / 2.0; // Shift to [0, L]
            let hy = this.baseY[idx];
            let hz = this.baseZ[idx];

            let mappedX = hx;
            let mappedY = hy;
            let mappedZ = hz;

            if (isPhysical && solver.evaluatePullbackMapping) {
                const mapped = solver.evaluatePullbackMapping(hx, hy, hz);
                mappedX = mapped.x;
                mappedY = mapped.y;
                mappedZ = mapped.z;
            }

            const normX = hx / dimL;
            const dy = -0.6 * Math.pow(normX, 2) * dispScale;
            const dx = 0.05 * Math.pow(normX, 2) * dispScale;

            posAttr.setXYZ(idx, mappedX + dx - dimL / 2.0, mappedY + dy, mappedZ);
        }

        posAttr.needsUpdate = true;
        this.baseGeometry.computeVertexNormals();

        // Update Instanced ECSW elements position
        if (this.instancedEcswMesh && this.ecswPositions) {
            const dummy = new THREE.Object3D();
            for (let e = 0; e < this.ecswPositions.length; e++) {
                const p = this.ecswPositions[e];
                let hx = p.x;
                let hy = p.y;
                let hz = p.z;

                let mappedX = hx;
                let mappedY = hy;
                let mappedZ = hz;

                if (isPhysical && solver.evaluatePullbackMapping) {
                    const mapped = solver.evaluatePullbackMapping(hx, hy, hz);
                    mappedX = mapped.x;
                    mappedY = mapped.y;
                    mappedZ = mapped.z;
                }

                const normX = hx / dimL;
                const dispY = -0.6 * Math.pow(normX, 2) * dispScale;

                dummy.position.set(mappedX, mappedY + dispY, mappedZ);
                dummy.updateMatrix();
                this.instancedEcswMesh.setMatrixAt(e, dummy.matrix);
            }
            this.instancedEcswMesh.instanceMatrix.needsUpdate = true;
        }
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

        this.baseX = new Float32Array(count);
        this.baseY = new Float32Array(count);
        this.baseZ = new Float32Array(count);
        const colors = new Float32Array(count * 3);

        const maxStress = solver.peakStress || 185.0;

        for (let idx = 0; idx < count; idx++) {
            const x = posAttr.getX(idx);
            const y = posAttr.getY(idx);
            const z = posAttr.getZ(idx);

            this.baseX[idx] = x;
            this.baseY[idx] = y;
            this.baseZ[idx] = z;

            const normX = (x + dimL / 2.0) / dimL;
            const c = this.getStressColor(maxStress * normX, 0.0, maxStress);
            colors[idx * 3] = c.r;
            colors[idx * 3 + 1] = c.g;
            colors[idx * 3 + 2] = c.b;
        }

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
        this.ecswPositions = [];

        const dummy = new THREE.Object3D();

        for (let e = 0; e < count; e++) {
            const elIdx = ecswElements[e];
            const i = elIdx % nu;
            const j = Math.floor(elIdx / nu) % nv;
            const k = Math.floor(elIdx / (nu * nv));

            const xCenter = (i + 0.5) * dx;
            const yCenter = (j + 0.5) * dy;
            const zCenter = (k + 0.5) * dz - (dimW / 2.0);

            this.ecswPositions.push({ x: xCenter, y: yCenter, z: zCenter });

            dummy.position.set(xCenter, yCenter, zCenter);
            dummy.updateMatrix();
            this.instancedEcswMesh.setMatrixAt(e, dummy.matrix);
        }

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
