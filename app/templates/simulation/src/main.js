/**
 * Entry point: connects the UI to the model. Keep it short; logic belongs in core/,
 * reduction/ (ROM, hyper-reduction) or ui/.
 */
import { solveCantilever } from './core/model.js';
import { readInputs, renderResult, renderError } from './ui/view.js';

function run() {
    try {
        renderResult(solveCantilever(readInputs()));
    } catch (err) {
        renderError(err);
    }
}

document.getElementById('btn-solve').addEventListener('click', run);
run();
