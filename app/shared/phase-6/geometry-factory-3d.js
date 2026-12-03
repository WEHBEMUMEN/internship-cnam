/**
 * Phase 6 / 6a - 3D Isogeometric Analysis Geometry Factory
 * Generates 3D Trivariate B-Spline Solid Patches (Control Point Net & Knot Vectors)
 */

class GeometryFactory3D {
    /**
     * Generate an open uniform knot vector for degree p and n control points
     */
    static generateKnotVector(n, p) {
        const knot = [];
        for (let i = 0; i <= p; i++) knot.push(0);
        const numInternal = n - p - 1;
        for (let i = 1; i <= numInternal; i++) {
            knot.push(i / (numInternal + 1));
        }
        for (let i = 0; i <= p; i++) knot.push(1);
        return knot;
    }

    /** Greville abscissae of a knot vector: control points placed there make the parametrisation linear. */
    static greville(knot, n, p) {
        return Array.from({ length: n }, (_, i) => { let s = 0; for (let k = 1; k <= p; k++) s += knot[i + k]; return s / p; });
    }

    /**
     * 3D Solid Cantilever Beam: [0, L] x [0, H] x [-W/2, W/2]
     * Control points at the Greville abscissae, so that x = L·s, y = H·t, z = W·(v − ½) exactly. (Equally spaced
     * control points describe the same box with a non-uniform parametrisation.)
     */
    static createCantileverBeam(nu = 8, nv = 4, nw = 4, L = 10.0, H = 2.0, W = 2.0, p = 2, q = 2, r = 2) {
        const nU = nu + p;
        const nV = nv + q;
        const nW = nw + r;

        const knotU = this.generateKnotVector(nU, p);
        const knotV = this.generateKnotVector(nV, q);
        const knotW = this.generateKnotVector(nW, r);

        const gU = this.greville(knotU, nU, p), gV = this.greville(knotV, nV, q), gW = this.greville(knotW, nW, r);
        const controlPoints = [];
        for (let i = 0; i < nU; i++) {
            const uArr = [];
            const x = gU[i] * L;
            for (let j = 0; j < nV; j++) {
                const vArr = [];
                const y = gV[j] * H;
                for (let k = 0; k < nW; k++) {
                    const z = gW[k] * W - (W / 2.0); // Center around z=0
                    vArr.push({ x, y, z, w: 1.0 });
                }
                uArr.push(vArr);
            }
            controlPoints.push(uArr);
        }

        return {
            type: 'cantilever',
            nU, nV, nW,
            p, q, r,
            knotU, knotV, knotW,
            controlPoints,
            dimensions: { L, H, W },
            elementsU: nu,
            elementsV: nv,
            elementsW: nw
        };
    }

    /**
     * 3D Curved Arch Solid
     */
    static createCurvedArch(nu = 8, nv = 4, nw = 4, R_in = 4.0, R_out = 6.0, depth = 2.0, p = 2, q = 2, r = 2) {
        const nU = nu + p;
        const nV = nv + q;
        const nW = nw + r;

        const knotU = this.generateKnotVector(nU, p);
        const knotV = this.generateKnotVector(nV, q);
        const knotW = this.generateKnotVector(nW, r);

        const controlPoints = [];
        const totalAngle = Math.PI / 2; // 90 degree arch

        for (let i = 0; i < nU; i++) {
            const uArr = [];
            const theta = (i / (nU - 1)) * totalAngle;
            for (let j = 0; j < nV; j++) {
                const vArr = [];
                const radius = R_in + (j / (nV - 1)) * (R_out - R_in);
                for (let k = 0; k < nW; k++) {
                    const z = (k / (nW - 1)) * depth - (depth / 2.0);
                    const x = radius * Math.cos(theta);
                    const y = radius * Math.sin(theta);
                    vArr.push({ x, y, z, w: 1.0 });
                }
                uArr.push(vArr);
            }
            controlPoints.push(uArr);
        }

        return {
            type: 'arch',
            nU, nV, nW,
            p, q, r,
            knotU, knotV, knotW,
            controlPoints,
            dimensions: { R_in, R_out, depth },
            elementsU: nu,
            elementsV: nv,
            elementsW: nw
        };
    }

    /**
     * 3D Hollow Thick Cylinder
     */
    static createHollowCylinder(nu = 8, nv = 4, nw = 4, R_in = 2.0, R_out = 4.0, height = 8.0, p = 2, q = 2, r = 2) {
        const nU = nu + p;
        const nV = nv + q;
        const nW = nw + r;

        const knotU = this.generateKnotVector(nU, p);
        const knotV = this.generateKnotVector(nV, q);
        const knotW = this.generateKnotVector(nW, r);

        const controlPoints = [];
        const totalAngle = Math.PI * 2 / 3; // 120 degree sector

        for (let i = 0; i < nU; i++) {
            const uArr = [];
            const theta = (i / (nU - 1)) * totalAngle;
            for (let j = 0; j < nV; j++) {
                const vArr = [];
                const radius = R_in + (j / (nV - 1)) * (R_out - R_in);
                for (let k = 0; k < nW; k++) {
                    const y = (k / (nW - 1)) * height;
                    const x = radius * Math.cos(theta);
                    const z = radius * Math.sin(theta);
                    vArr.push({ x, y, z, w: 1.0 });
                }
                uArr.push(vArr);
            }
            controlPoints.push(uArr);
        }

        return {
            type: 'cylinder',
            nU, nV, nW,
            p, q, r,
            knotU, knotV, knotW,
            controlPoints,
            dimensions: { R_in, R_out, height },
            elementsU: nu,
            elementsV: nv,
            elementsW: nw
        };
    }
}

if (typeof window !== 'undefined') {
    window.GeometryFactory3D = GeometryFactory3D;
}
if (typeof module !== 'undefined' && module.exports) {
    module.exports = { GeometryFactory3D };
}
