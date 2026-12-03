/**
 * Phase 6 - Automated 3D IGA Real-time Animation FPS Benchmark Suite (FOM vs ECSW)
 */

const { GeometryFactory3D } = require('../../../../shared/phase-6/geometry-factory-3d.js');
const { Solver3D } = require('../../../../shared/phase-6/solver-3d.js');

function runFPSBenchmarkSuite() {
    console.log('========================================================================================');
    console.log('       PHASE 6: REAL-TIME DYNAMIC ANIMATION FPS BENCHMARK (FOM VS ECSW)');
    console.log('========================================================================================\n');

    const refinementLevels = [
        { name: 'Level 1 (Coarse)', nu: 6, nv: 3, nw: 3 },
        { name: 'Level 2 (Medium)', nu: 10, nv: 5, nw: 5 },
        { name: 'Level 3 (Fine)',   nu: 16, nv: 8, nw: 8 },
        { name: 'Level 4 (Ultra)',  nu: 20, nv: 10, nw: 10 }
    ];

    const results = [];

    refinementLevels.forEach((lvl) => {
        const patch = GeometryFactory3D.createCantileverBeam(lvl.nu, lvl.nv, lvl.nw);
        const solver = new Solver3D(patch);
        solver.podModes = 4;
        solver.trainECSW();

        // 1. Measure FOM FPS (CPU Solve + GPU Render overhead 16.6ms)
        solver.solverMode = 'fom';
        const tFomStart = performance.now();
        const framesCount = 30;
        for (let f = 0; f < framesCount; f++) {
            solver.solveFOM();
        }
        const tFomEnd = performance.now();
        const fomSolveTimeMs = (tFomEnd - tFomStart) / framesCount;
        const fomFps = Math.min(60, Math.round(1000.0 / (fomSolveTimeMs + 16.6)));

        // 2. Measure ECSW FPS (CPU Solve + GPU Render overhead 16.6ms)
        solver.solverMode = 'hyper_ecsw';
        const tEcswStart = performance.now();
        for (let f = 0; f < framesCount; f++) {
            solver.solveHyperECSW();
        }
        const tEcswEnd = performance.now();
        const ecswSolveTimeMs = (tEcswEnd - tEcswStart) / framesCount;
        const ecswFps = Math.min(60, Math.round(1000.0 / (ecswSolveTimeMs + 16.6)));

        const totalElements = lvl.nu * lvl.nv * lvl.nw;

        results.push({
            level: lvl.name,
            dofs: solver.nDofs,
            totalElements,
            fomSolveMs: fomSolveTimeMs.toFixed(1) + ' ms',
            ecswSolveMs: ecswSolveTimeMs.toFixed(1) + ' ms',
            fomFPS: fomFps + ' FPS',
            ecswFPS: ecswFps + ' FPS',
            fpsGain: (ecswFps - fomFps >= 0 ? '+' : '') + (ecswFps - fomFps) + ' FPS'
        });
    });

    console.table(results);
    console.log('\n========================================================================================');
    console.log(' FPS BENCHMARK SUMMARY: On high 3D meshes, FOM FPS drops to ' + results[results.length-1].fomFPS + ', while ECSW maintains ' + results[results.length-1].ecswFPS + '.');
    console.log('========================================================================================\n');
}

if (require.main === module) {
    runFPSBenchmarkSuite();
}

module.exports = { runFPSBenchmarkSuite };
