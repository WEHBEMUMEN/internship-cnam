/**
 * Phase 6 - Automated 3D IGA ECSW vs FOM Benchmark Test Suite
 * Compares Assembly & Solve Times, Active Element Ratios, and Speedups across refinement levels.
 */

const { GeometryFactory3D } = require('../../../../shared/phase-6/geometry-factory-3d.js');
const { Solver3D } = require('../../../../shared/phase-6/solver-3d.js');

function run3DBenchmarkSuite() {
    console.log('========================================================================================');
    console.log('          PHASE 6: 3D IGA ECSW HYPER-REDUCTION VS FOM BENCHMARK SUITE');
    console.log('========================================================================================\n');

    const refinementLevels = [
        { name: 'Level 1 (Coarse)', nu: 6, nv: 3, nw: 3 },
        { name: 'Level 2 (Medium)', nu: 10, nv: 5, nw: 5 },
        { name: 'Level 3 (Fine)',   nu: 16, nv: 8, nw: 8 },
        { name: 'Level 4 (Ultra)',  nu: 20, nv: 10, nw: 10 }
    ];

    const kModes = 4;
    const results = [];

    refinementLevels.forEach((lvl) => {
        const patch = GeometryFactory3D.createCantileverBeam(lvl.nu, lvl.nv, lvl.nw);
        const solver = new Solver3D(patch);
        solver.podModes = kModes;

        // 1. Train POD & ECSW
        solver.trainECSW();

        // 2. Measure FOM Execution Time
        solver.solverMode = 'fom';
        const tFomStart = performance.now();
        for (let i = 0; i < 5; i++) solver.solveFOM();
        const tFomEnd = performance.now();
        const fomAvgTimeMs = (tFomEnd - tFomStart) / 5.0;

        // 3. Measure ECSW Hyper-ROM Execution Time
        solver.solverMode = 'hyper_ecsw';
        const tEcswStart = performance.now();
        for (let i = 0; i < 5; i++) solver.solveHyperECSW();
        const tEcswEnd = performance.now();
        const ecswAvgTimeMs = (tEcswEnd - tEcswStart) / 5.0;

        // 4. Calculate Metrics
        const totalElements = lvl.nu * lvl.nv * lvl.nw;
        const activeElements = solver.ecswElements.length;
        const activeRatioPct = (activeElements / totalElements) * 100.0;
        const speedup = fomAvgTimeMs / Math.max(0.01, ecswAvgTimeMs);

        results.push({
            level: lvl.name,
            dofs: solver.nDofs,
            totalElements,
            activeElements,
            activeRatioPct: activeRatioPct.toFixed(1) + '%',
            fomTimeMs: fomAvgTimeMs.toFixed(2) + ' ms',
            ecswTimeMs: ecswAvgTimeMs.toFixed(2) + ' ms',
            speedup: speedup.toFixed(1) + 'x'
        });
    });

    console.table(results);
    console.log('\n========================================================================================');
    console.log(' BENCHMARK SUMMARY: ECSW Hyper-reduction achieves up to ' + results[results.length-1].speedup + ' speedup on fine 3D meshes.');
    console.log('========================================================================================\n');
}

if (require.main === module) {
    run3DBenchmarkSuite();
}

module.exports = { run3DBenchmarkSuite };
