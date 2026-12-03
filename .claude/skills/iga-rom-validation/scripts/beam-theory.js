#!/usr/bin/env node
/**
 * Analytic references for a cantilever with a tip load P (length L, height H, thickness t).
 *
 *   timoshenkoTip(...)  linear tip deflection, bending + shear (kappa = 5/6)
 *   elastica(P, L, EI)  exact large-deflection (inextensible Euler-Bernoulli) tip displacement, by shooting
 *   firstBendingFrequency(...)  omega_1 = 1.8751^2 * sqrt(EI / (rho A L^4))
 *
 * CLI self-check against Bisshopp & Drucker (1945):  node beam-theory.js
 *   alpha = P L^2 / EI = 1  ->  v/L = 0.3017, u/L = 0.0566
 *   alpha = 2               ->  v/L = 0.4935, u/L = 0.1606
 *
 * Use plane-strain E' = E / (1 - nu^2) in EI when the IGA solver runs plane strain (IGANonlinearSolver default),
 * plain E for plane stress (5.3b MappingSolver, IGA2DSolver).
 */

function bendingStiffness({ E, nu = 0.3, H, t = 1, planeStrain = false }) {
  const Ee = planeStrain ? E / (1 - nu * nu) : E;
  return Ee * t * H ** 3 / 12;
}

function timoshenkoTip({ P, L, E, nu = 0.3, H, t = 1, planeStrain = false }) {
  const EI = bendingStiffness({ E, nu, H, t, planeStrain });
  const G = E / (2 * (1 + nu));
  const kGA = (5 / 6) * G * H * t;
  return P * L ** 3 / (3 * EI) + P * L / kGA;
}

/** Exact elastica: returns tip vertical deflection v, horizontal shortening u, tip rotation (rad). */
function elastica(P, L, EI, n = 20000) {
  const k = P / EI;
  // Integrate from the free end (moment 0) to the clamp; theta' = m, m' = -k cos(theta). RK2 (midpoint).
  const shoot = (thTip) => {
    let th = thTip, m = 0, x = 0, y = 0;
    const ds = L / n;
    for (let s = 0; s < n; s++) {
      const thMid = th + 0.5 * ds * m;
      const mMid = m + 0.5 * ds * k * Math.cos(th);
      x += ds * Math.cos(thMid);
      y += ds * Math.sin(thMid);
      th -= ds * mMid;
      m += ds * k * Math.cos(thMid);
    }
    return { thClamp: th, x, y };
  };
  let lo = 0, hi = Math.PI / 2 - 1e-12;
  for (let i = 0; i < 80; i++) {
    const mid = (lo + hi) / 2;
    if (shoot(mid).thClamp > 0) hi = mid; else lo = mid;
  }
  const thTip = (lo + hi) / 2;
  const r = shoot(thTip);
  return { v: r.y, u: L - r.x, thetaTip: thTip };
}

function firstBendingFrequency({ L, EI, rho, A }) {
  return 1.875104 ** 2 * Math.sqrt(EI / (rho * A * L ** 4));
}

module.exports = { bendingStiffness, timoshenkoTip, elastica, firstBendingFrequency };

if (require.main === module) {
  const ref = { 1: [0.3017, 0.0566], 2: [0.4935, 0.1606] };
  console.log('alpha   v/L      u/L     (Bisshopp & Drucker)');
  let ok = true;
  for (const alpha of [0.5, 1, 2, 3, 5, 10]) {
    const r = elastica(alpha, 1, 1);
    const tag = ref[alpha] ? `   ref ${ref[alpha][0].toFixed(4)} / ${ref[alpha][1].toFixed(4)}` : '';
    if (ref[alpha] && (Math.abs(r.v - ref[alpha][0]) > 5e-4 || Math.abs(r.u - ref[alpha][1]) > 5e-4)) ok = false;
    console.log(`${String(alpha).padEnd(6)} ${r.v.toFixed(4)}   ${r.u.toFixed(4)}${tag}`);
  }
  console.log(ok ? 'PASS elastica matches reference values' : 'FAIL elastica reference mismatch');
  process.exit(ok ? 0 : 1);
}
