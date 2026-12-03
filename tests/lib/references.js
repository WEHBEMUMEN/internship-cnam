/**
 * Analytic references used by the phase tests. Each one is independent of the page code.
 */

// Clamped–clamped Euler–Bernoulli beam, point load P at x = a, length L (Roark).
function clampedClampedPointLoad(x, a, P, EI, L = 1) {
    const b = L - a;
    if (x <= a) return P * b * b * x * x / (6 * EI * L ** 3) * (3 * a * L - (L + 2 * a) * x);
    const lx = L - x;
    return P * a * a * lx * lx / (6 * EI * L ** 3) * (3 * b * L - (L + 2 * b) * lx);
}

// Cantilever tip deflection with shear (Timoshenko), rectangular section, plane stress or strain.
function timoshenkoTip({ P, L, H, t = 1, E, nu, planeStrain = false }) {
    const Eeff = planeStrain ? E / (1 - nu * nu) : E;
    const I = t * H ** 3 / 12, A = t * H, G = E / (2 * (1 + nu));
    return P * L ** 3 / (3 * Eeff * I) + P * L / ((5 / 6) * G * A);
}

// Exact large-deflection cantilever with tip load (elastica), by shooting on θ(s).
// Returns { v, u } tip deflections (transverse, axial shortening).
function elastica(P, L, EI) {
    const alpha = P * L * L / EI;
    // θ'' = −α cos θ on s ∈ [0, 1], θ(0) = 0 (clamped), θ'(1) = 0 (free end); shoot on k = θ'(0)
    const integrate = (k, n = 4000) => {
        let th = 0, w = k, x = 0, y = 0; const h = 1 / n;
        const f = (th, w) => [w, -alpha * Math.cos(th)];
        for (let i = 0; i < n; i++) {
            const k1 = f(th, w), k2 = f(th + h / 2 * k1[0], w + h / 2 * k1[1]), k3 = f(th + h / 2 * k2[0], w + h / 2 * k2[1]), k4 = f(th + h * k3[0], w + h * k3[1]);
            const thN = th + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
            const wN = w + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
            // positions with Simpson on the step
            const thm = th + h / 2 * k1[0] + h * h / 8 * k1[1];
            x += h / 6 * (Math.cos(th) + 4 * Math.cos(thm) + Math.cos(thN));
            y += h / 6 * (Math.sin(th) + 4 * Math.sin(thm) + Math.sin(thN));
            th = thN; w = wN;
        }
        return { th, w, x, y };
    };
    // θ'(1) = 0 condition; bisection on k = θ'(0) in [0, α]
    let lo = 0, hi = Math.max(alpha, 1e-9) * 1.0001;
    for (let it = 0; it < 200; it++) {
        const mid = (lo + hi) / 2;
        if (integrate(mid).w > 0) hi = mid; else lo = mid;
    }
    const r = integrate((lo + hi) / 2);
    return { v: r.y * L, u: (1 - r.x) * L, alpha };
}

// Kirsch: infinite plate with a circular hole under remote uniaxial tension σ (along x).
// Stress concentration at the hole edge, top point (θ = 90°): σxx = 3σ.
function kirsch(r, theta, a, sigma) {
    const a2 = a * a / (r * r), a4 = a2 * a2;
    const srr = sigma / 2 * (1 - a2) + sigma / 2 * (1 - 4 * a2 + 3 * a4) * Math.cos(2 * theta);
    const stt = sigma / 2 * (1 + a2) - sigma / 2 * (1 + 3 * a4) * Math.cos(2 * theta);
    const srt = -sigma / 2 * (1 + 2 * a2 - 3 * a4) * Math.sin(2 * theta);
    const c = Math.cos(theta), s = Math.sin(theta);
    return {
        sxx: srr * c * c + stt * s * s - 2 * srt * s * c,
        syy: srr * s * s + stt * c * c + 2 * srt * s * c,
        sxy: (srr - stt) * s * c + srt * (c * c - s * s),
    };
}

// First bending natural frequency of a cantilever (rad/s), Euler–Bernoulli.
function cantileverOmega1(EI, rhoA, L) { return 1.8751040687 ** 2 * Math.sqrt(EI / (rhoA * L ** 4)); }

module.exports = { clampedClampedPointLoad, timoshenkoTip, elastica, kirsch, cantileverOmega1 };
