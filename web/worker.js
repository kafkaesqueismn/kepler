let engine;

async function load() {
  const response = await fetch(new URL('./kepler.wasm', import.meta.url));
  if (!response.ok) throw new Error(`Loading Kepler failed (HTTP ${response.status})`);
  const { instance } = await WebAssembly.instantiate(await response.arrayBuffer());
  return instance.exports;
}

// A call may grow wasm memory. Read the current buffer after each call and
// transfer only slices, leaving the engine's working memory in the worker.
function result(wasm, count, width, extra) {
  if (count === -1) throw new Error('Invalid simulation parameters');
  if (count <= 0) throw new Error('Simulation could not complete within numerical limits');
  return new Float64Array(wasm.memory.buffer, wasm.output(), count * width + extra);
}

function solar(wasm) {
  const start = performance.now();
  const models = ['newton', 'einstein'];
  for (let year = 0; year <= 30; year++) {
    for (const [index, model] of models.entries()) {
      const data = result(wasm, wasm.solar_year(index, year), 60, 10);
      const states = data.slice(0, -10);
      const errors = data.slice(-10);
      self.postMessage({ type: 'solar', model, year, states, errors }, [states.buffer, errors.buffer]);
    }
  }
  self.postMessage({ type: 'solar-done', ms: performance.now() - start });
}

function chaos(wasm, { id, preset, nudge, time, dt }) {
  const start = performance.now();
  const index = ['burrau', 'eight'].indexOf(preset);
  if (index < 0 || ![nudge, time, dt].every(Number.isFinite) ||
      time <= 0 || time > 100 || dt < 0.001) {
    throw new Error('Expected burrau or eight, a finite nudge, 0 < time <= 100 and dt >= 0.001');
  }
  const energy = [];
  function run(offset) {
    const data = result(wasm, wasm.chaos_run(index, offset, time, dt), 6, 1);
    energy.push(data.at(-1));
    return data.slice(0, -1);
  }
  const original = run(0);
  const nudged = run(nudge);
  self.postMessage({
    type: 'chaos', id, preset, nudge, dt, count: original.length / 6,
    original, nudged, energy, ms: performance.now() - start,
  }, [original.buffer, nudged.buffer]);
}

self.onmessage = async ({ data }) => {
  const request = data?.type;
  try {
    if (request !== 'solar' && request !== 'chaos') throw new Error('Unknown request');
    const wasm = await (engine ??= load().catch(error => {
      engine = undefined;
      throw error;
    }));
    if (request === 'solar') solar(wasm);
    else chaos(wasm, data);
  } catch (error) {
    self.postMessage({ type: 'error', request, id: data?.id, message: error.message });
  }
};
