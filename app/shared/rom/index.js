/**
 * ES module entry point for the shared POD/Galerkin ROM engine.
 *
 *   import { ROMEngine } from '../../shared/rom/index.js';
 *
 * ROMEngine uses window.mlMatrix (Matrix, SVD), so the page must load ml-matrix first:
 *   <script src="https://cdn.jsdelivr.net/npm/ml-matrix@6.11.1/matrix.umd.js"></script>
 */
import './rom-engine.js';

export const { ROMEngine } = window;
