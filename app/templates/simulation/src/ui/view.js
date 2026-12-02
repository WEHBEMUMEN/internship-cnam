/**
 * UI: reads the controls and renders results. No physics here.
 */
export function readInputs() {
    return {
        E: Number(document.getElementById('input-E').value),
        nu: Number(document.getElementById('input-nu').value),
        load: Number(document.getElementById('input-load').value),
    };
}

export function renderResult({ maxDisp, ms, dofs }) {
    document.getElementById('out-disp').textContent = maxDisp.toExponential(4);
    document.getElementById('out-dofs').textContent = dofs;
    document.getElementById('out-time').textContent = `${ms.toFixed(1)} ms`;
}

export function renderError(err) {
    document.getElementById('out-disp').textContent = `Error: ${err.message}`;
    console.error(err);
}
