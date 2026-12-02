# Simulations

One folder per phase. Each folder is a standalone page that the hub ([../index.html](../index.html)) and the playground ([../playground.html](../playground.html)) link to.

## Starting a new phase

1. Copy [`../templates/simulation/`](../templates/simulation/) to `iga-sim-<phase>/` (for example `iga-sim-6.1` or `iga-sim-6.1a`).
2. Edit the page title and heading, then replace `src/core/model.js` with your problem.
3. Register the page:
   - Hub: add a card to [`../index.html`](../index.html).
   - Playground: add an entry to `SIM_CONFIG` in [`../playground.html`](../playground.html) with `title`, `desc`, `url` and `theory`.
4. Add the theory page as `theory/theory-<phase>.html`.

The template sits at the same folder depth as the simulation folders, so its relative paths (`../../shared/…`, `../../../index.css`) keep working after you copy it.

## Folder layout for new phases

```
iga-sim-<phase>/
  index.html          markup and styles only; one <script type="module" src="src/main.js">
  src/
    main.js           entry point: connects UI events to the model
    core/             geometry, assembly, solvers (no DOM access, runs in Node)
    reduction/        POD / DEIM / ECSW / ROM code, if the phase has any
    ui/               DOM, charts, Three.js rendering
```

- Use ES modules (`import` / `export`) instead of script order and globals. Shared engines have module entry points: `../../shared/iga/index.js` and `../../shared/rom/index.js`.
- Keep `core/` free of DOM access so the physics can be checked in Node. The template's `core/model.js` shows how.
- If two phases need the same file, put it in [`../shared/`](../shared/) instead of copying it.
- No `?v=N` cache-busting suffixes are needed for new code.

## Older phases

Phases up to 6a use older layouts: flat `src/` folders, classic `<script>` tags with globals, and version suffixes in file names. They work as they are. Change them only when you are already working on that phase. Converting an old page to modules also changes the order its scripts run in, so test it in the browser afterwards.
