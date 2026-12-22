import assert from 'node:assert/strict';
import { on } from 'node:events';
import { readFile } from 'node:fs/promises';
import { isMainThread, parentPort, Worker } from 'node:worker_threads';

const url = new URL('./kepler.wasm', import.meta.url);

if (isMainThread) {
  const bytes = await readFile(url);
  const { instance: { exports: wasm } } = await WebAssembly.instantiate(bytes);
  console.log(`kepler.wasm: ${bytes.length} bytes`);
  assert.ok(wasm.solar_year(2, 0) < 0);
  assert.ok(wasm.solar_year(0, 1) < 0);
  assert.equal(wasm.solar_year(0, 0), 1);
  assert.ok(wasm.solar_year(0, 2) < 0);
  assert.ok(wasm.solar_year(1, -1) < 0);
  assert.ok(wasm.chaos_run(2, 0, 1, 0.1) < 0);
  assert.ok(wasm.chaos_run(0, NaN, 1, 0.1) < 0);
  assert.ok(wasm.chaos_run(0, Number.MAX_VALUE, 1, 0.1) < 0);
  assert.ok(wasm.chaos_run(1, 0, 101, 0.1) < 0);
  assert.ok(wasm.chaos_run(1, 0, 1, 0) < 0);
  assert.equal(wasm.chaos_run(1, 0, 0.3, 0.1), 4);
  assert.equal(wasm.chaos_run(1, 0, 0.29, 0.1), 3);
  assert.equal(wasm.chaos_run(1, 0, 100, 0.001), 100001);

  const worker = new Worker(new URL(import.meta.url));
  const messages = on(worker, 'message', { signal: AbortSignal.timeout(30000) });
  async function receive() {
    return (await messages.next()).value[0];
  }
  try {
    worker.postMessage({ type: 'solar' });
    for (let year = 0; year <= 30; year++) {
      for (const model of ['newton', 'einstein']) {
        checkSolar(await receive(), year, model);
      }
    }
    const done = await receive();
    assert.equal(done.type, 'solar-done');
    assert.ok(Number.isFinite(done.ms) && done.ms > 0);
    console.log(`Solar, both models including transfers: ${done.ms.toFixed(1)} ms`);

    const eight = { type: 'chaos', id: 17, preset: 'eight', nudge: 0,
      time: 6.32591398, dt: 6.32591398 / 1000 };
    for (const change of [{ type: 'other' }, { preset: 'unknown' }, { time: 0 }, { time: 101 },
      { dt: 0.0009 }, { dt: Infinity }, { nudge: NaN }, { nudge: '0' }, { nudge: Number.MAX_VALUE }]) {
      const bad = { ...eight, ...change };
      worker.postMessage(bad);
      const error = await receive();
      assert.equal(error.type, 'error');
      assert.equal(error.request, bad.type);
      assert.ok(typeof error.message === 'string' && error.message.length);
    }
    worker.postMessage(eight);
    const orbit = await receive();
    checkChaos(orbit, eight, 1001);
    assert.deepEqual(orbit.original, orbit.nudged);
    assert.equal(orbit.energy[0], orbit.energy[1]);
    for (let i = 0; i < 6; i++) near(orbit.original[6000 + i], orbit.original[i], 1e-6);

    const burrau = { type: 'chaos', id: 18, preset: 'burrau', nudge: 1e-6, time: 70, dt: 0.001 };
    worker.postMessage(burrau);
    const paths = await receive();
    checkChaos(paths, burrau, 70001);
    assert.deepEqual([...paths.original.slice(0, 6)], [1, 3, -2, -1, 1, -1]);
    assert.deepEqual([...paths.nudged.slice(0, 6)], [1 + burrau.nudge, 3, -2, -1, 1, -1]);
    checkEscape(paths.original, burrau.dt);
    console.log('Physics, worker messages and input checks passed');
  } finally {
    await worker.terminate();
  }
} else {
  // Supply the browser interfaces to the actual worker module, using local bytes.
  globalThis.fetch = async path => {
    assert.equal(path.href, url.href);
    return new Response(await readFile(path));
  };
  globalThis.self = {
    postMessage(data, transfer) {
      parentPort.postMessage(data, transfer);
      for (const field of Object.values(data)) {
        if (field instanceof Float64Array) assert.equal(field.buffer.byteLength, 0);
      }
    },
  };
  await import('./worker.js');
  parentPort.on('message', data => self.onmessage({ data }));
}

function near(value, expected, tolerance) {
  assert.ok(Math.abs(value - expected) < tolerance, `${value} vs ${expected}`);
}

function floats(array, length) {
  assert.ok(array instanceof Float64Array);
  assert.equal(array.length, length);
  assert.ok(array.every(Number.isFinite));
}

function checkSolar(message, year, model) {
  assert.equal(message.type, 'solar');
  assert.equal(message.model, model);
  assert.equal(message.year, year);
  const { states, errors } = message;
  floats(states, year ? 12000 : 60);
  floats(errors, 10);
  assert.equal(errors[0], 0);
  for (let i = 0; i < states.length; i += 60) {
    for (let k = 0; k < 6; k++) assert.equal(states[i + k], 0);
  }
  if (year === 0) {
    assert.deepEqual(errors, new Float64Array(10));
    // Earth minus Sun at J2000, from data/horizons.csv.
    near(states[18], -27566740.48281145 + 1067706.805380953, 1e-6);
    near(states[21], -29.78494749851088 - 0.009312571926520472, 1e-12);
  }
  if (year === 30) {
    near(errors[1], model === 'newton' ? 5318.7 : 1.28, 0.05);
    near(errors[3], model === 'newton' ? 1826.8 : 4.07, 0.05);
    near(errors[4], model === 'newton' ? 479.6 : 477.2, 0.5); // relative to Earth
    console.log(`${model}: Mercury ${errors[1].toFixed(3)} km, Earth ${errors[3].toFixed(3)} km`);
  }
}

function checkChaos(message, request, count) {
  for (const key of ['type', 'id', 'preset', 'nudge', 'dt']) assert.equal(message[key], request[key]);
  assert.equal(message.count, count);
  floats(message.original, count * 6);
  floats(message.nudged, count * 6);
  assert.ok(Array.isArray(message.energy) && message.energy.length === 2);
  assert.ok(message.energy.every(e => e >= 0 && e < 1e-6));
  assert.ok(Number.isFinite(message.ms) && message.ms >= 0);
}

function checkEscape(path, dt) {
  // Estimate final relative velocities from the last two samples.
  const pair = (a, i) => a[i + 4] - a[i + 2];
  const escape = (a, i) => a[i] - (4 * a[i + 2] + 5 * a[i + 4]) / 9;
  for (const relative of [pair, escape]) {
    const i = path.length - 6;
    const x = relative(path, i), y = relative(path, i + 1);
    const vx = (x - relative(path, i - 6)) / dt;
    const vy = (y - relative(path, i - 5)) / dt;
    const mu = relative === pair ? 9 : 12;
    const energy = (vx * vx + vy * vy) / 2 - mu / Math.hypot(x, y);
    if (relative === pair) assert.ok(energy < 0, '4 and 5 are bound');
    else assert.ok(energy > 0 && x * vx + y * vy > 0, '3 is escaping');
  }
}
