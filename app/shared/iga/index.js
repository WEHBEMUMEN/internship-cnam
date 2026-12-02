/**
 * ES module entry point for the shared 2D IGA engine.
 *
 *   import { NURBS2D, NURBSPresets, IGA2DSolver } from '../../shared/iga/index.js';
 *
 * The engine files are still classic scripts: older pages load them with <script src>
 * and use the window globals they define. Importing them here runs the same files in
 * module scope (they detect that `module` is undefined and assign to window), and this
 * file re-exports those globals so new pages can use import instead of script order.
 */
import './nurbs-2d.js';
import './nurbs-presets.js';
import './refine-utils.js';
import './iga-solver-2d.js';
import './iga-nonlinear.js';

export const {
    NURBS2D,
    NURBSPresets,
    RefineUtils,
    GaussQuadrature2D,
    IGA2DSolver,
    IGANonlinearSolver,
} = window;
