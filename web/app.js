// The page only draws. Every position comes from the Rust engine, running in worker.js.

const $ = (id) => document.getElementById(id);
const sky = $("sky");
const ctx = sky.getContext("2d");
const css = getComputedStyle(document.documentElement);
const [NIGHT, BONE, DUST, NEWTON, EINSTEIN] = ["--night", "--bone", "--dust", "--newton", "--einstein"].map((n) => css.getPropertyValue(n).trim());
const SMALL = matchMedia("(max-width: 859px), (max-height: 619px)"); // same as style.css
const calm = matchMedia("(prefers-reduced-motion: reduce)");

const YEARS = 30;
const PER_YEAR = 200; // samples the engine sends for each year
const YEAR_SECONDS = 365.25 * 86400;
const SAMPLE_SECONDS = YEAR_SECONDS / PER_YEAR;
const J2000 = Date.UTC(2000, 0, 1, 12);
const MOON = 4, EARTH = 3;
// Order matches solar::BODIES. Size is the drawn radius in pixels, period in years.
const BODIES = [
  { name: "Sun", size: 9 },
  { name: "Mercury", size: 3, period: 0.2408, e: 0.206 },
  { name: "Venus", size: 4.4, period: 0.6152 },
  { name: "Earth", size: 4.6, period: 1 },
  { name: "Moon", size: 2.2, period: 0.0748 },
  { name: "Mars", size: 3.6, period: 1.8808, e: 0.093 },
  { name: "Jupiter", size: 8, period: 11.862 },
  { name: "Saturn", size: 7, period: 29.457 },
  { name: "Uranus", size: 5.6, period: 84.02 },
  { name: "Neptune", size: 5.6, period: 164.8 },
];

const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
const lerp = (a, b, f) => a + (b - a) * f;

let view = "solar";
const failures = { solar: "", chaos: "" }; // what went wrong, for each view
let playing = !calm.matches;

/* ---------- solar system ---------- */

const TOTAL = YEARS * PER_YEAR + 1;
const solar = {
  data: { newton: new Float64Array(TOTAL * 60), einstein: new Float64Array(TOTAL * 60) },
  errors: { newton: [], einstein: [] },
  years: { newton: -1, einstein: -1 }, // last whole year received
  time: 0, // years since 2000
  body: 1,
  yaw: -0.6, pitch: 0.95, // radians. A pitch of pi/2 looks straight down.
  scale: 1e-6, goal: 1e-6, // pixels per km
  stretch: 1000,
  chosenStretch: false, // true once the viewer has set it by hand
};

const ready = () => Math.min(solar.years.newton, solar.years.einstein);

/** Position of one body at a time in years, by cubic Hermite interpolation between samples. */
function at(model, body, years) {
  const s = clamp(years, 0, Math.max(0, solar.years[model])) * PER_YEAR;
  const n = Math.min(Math.floor(s), Math.max(0, solar.years[model]) * PER_YEAR - 1);
  const data = solar.data[model];
  if (n < 0) return [data[body * 6], data[body * 6 + 1], data[body * 6 + 2]];
  const f = s - n, g = 1 - f, a = (n * 10 + body) * 6, b = a + 60;
  const h00 = (1 + 2 * f) * g * g, h10 = f * g * g * SAMPLE_SECONDS;
  const h01 = f * f * (3 - 2 * f), h11 = -f * f * g * SAMPLE_SECONDS;
  return [0, 1, 2].map((k) => h00 * data[a + k] + h10 * data[a + 3 + k] + h01 * data[b + k] + h11 * data[b + 3 + k]);
}

/** Position on the page's terms: from the Sun, or from Earth when looking at the Moon. */
function place(model, body, years) {
  const p = at(model, body, years);
  if (solar.body !== MOON) return p;
  const e = at(model, EARTH, years);
  return [p[0] - e[0], p[1] - e[1], p[2] - e[2]];
}

/** Newton's position, with its distance from Einstein's multiplied so that it can be seen. */
function stretched(body, years) {
  const e = place("einstein", body, years), n = place("newton", body, years);
  return e.map((x, k) => x + (n[k] - x) * solar.stretch);
}

function project([x, y, z]) {
  const c = Math.cos(solar.yaw), s = Math.sin(solar.yaw);
  const across = x * c - y * s, away = x * s + y * c;
  const [cx, cy] = centre();
  return [
    cx + across * solar.scale,
    cy - (away * Math.sin(solar.pitch) + z * Math.cos(solar.pitch)) * solar.scale,
    away * Math.cos(solar.pitch) - z * Math.sin(solar.pitch), // larger is further away
  ];
}

let width = 0, height = 0;
let narrow = false;
const centre = () => (narrow ? [width / 2, height / 2] : [width * 0.56, height * 0.41]);
const reach = () => (narrow ? Math.min(width * 0.36, height * 0.42) : Math.min(width * 0.235, height * 0.36));

function trace(points, colour, widthPx, alphaFrom, alphaTo) {
  ctx.strokeStyle = colour;
  ctx.lineWidth = widthPx;
  const PIECES = 24, step = Math.max(1, Math.ceil((points.length - 1) / PIECES));
  for (let i = 0; i < points.length - 1; i += step) {
    ctx.globalAlpha = lerp(alphaFrom, alphaTo, i / (points.length - 1));
    ctx.beginPath();
    ctx.moveTo(points[i][0], points[i][1]);
    for (let j = i + 1; j <= Math.min(i + step, points.length - 1); j++) ctx.lineTo(points[j][0], points[j][1]);
    ctx.stroke();
  }
  ctx.globalAlpha = 1;
}

function dot(x, y, r, fill) {
  ctx.beginPath();
  ctx.arc(x, y, r, 0, 2 * Math.PI);
  ctx.fillStyle = fill;
  ctx.fill();
}

function drawSolar() {
  const now = solar.time, local = solar.body === MOON;
  const shown = local ? [EARTH, MOON] : BODIES.map((_, i) => i).filter((i) => i !== MOON);
  const labels = [];
  const discs = [];

  for (const i of shown) {
    const body = BODIES[i], chosen = i === solar.body;
    const p = project(place("einstein", i, now));
    if (body.period && !(local && i === EARTH)) {
      // One orbit, bright behind the planet and fading ahead. Slow planets show what has been computed.
      const from = Math.max(0, now - body.period * 0.72), to = Math.min(ready(), now + body.period * 0.28);
      const n = chosen ? 220 : 130, line = (path) => Array.from({ length: n + 1 }, (_, k) => project(path(lerp(from, to, k / n))));
      if (chosen && ready() > 0) {
        const back = Math.max(0, now - body.period * 0.55);
        trace(Array.from({ length: 121 }, (_, k) => project(stretched(i, lerp(back, now, k / 120)))), NEWTON, 1.5, 0.05, 0.95);
      }
      const colour = chosen ? EINSTEIN : DUST;
      const behind = Math.max(0.001, (now - from) / Math.max(1e-9, to - from));
      const points = line((t) => place("einstein", i, t)), cut = Math.max(1, Math.round(n * behind));
      trace(points.slice(0, cut + 1), colour, chosen ? 1.6 : 1, 0.12, chosen ? 1 : 0.62);
      trace(points.slice(cut), colour, chosen ? 1.2 : 1, chosen ? 0.35 : 0.2, 0.08);
      if (cut < points.length) trace([points[Math.max(0, cut)], p], colour, 1, 0.3, 0.3);
    }
    discs.push({ i, p, r: body.size * (chosen ? 1.25 : 1), fill: i === 0 ? BONE : chosen ? EINSTEIN : DUST });
    labels.push({ i, p, chosen });
  }

  discs.sort((a, b) => b.p[2] - a.p[2]);
  for (const d of discs) {
    dot(d.p[0], d.p[1], d.r + 2.5, NIGHT);
    dot(d.p[0], d.p[1], d.r, d.fill);
    if (d.i === 0) {
      ctx.beginPath();
      ctx.arc(d.p[0], d.p[1], d.r + 6, 0, 2 * Math.PI);
      ctx.strokeStyle = BONE;
      ctx.globalAlpha = 0.45;
      ctx.lineWidth = 1;
      ctx.stroke();
      ctx.globalAlpha = 1;
    }
  }

  if (ready() > 0) {
    const e = project(place("einstein", solar.body, now)), n = project(stretched(solar.body, now));
    ctx.strokeStyle = BONE;
    ctx.globalAlpha = 0.6;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(e[0], e[1]);
    ctx.lineTo(n[0], n[1]);
    ctx.stroke();
    ctx.globalAlpha = 1;
    dot(n[0], n[1], BODIES[solar.body].size * 1.25, NEWTON);
  }

  // Names, skipping any that would land on one already written.
  const written = [];
  ctx.font = `italic 17px Garamond, Georgia, serif`;
  ctx.textBaseline = "middle";
  for (const { i, p, chosen } of labels.sort((a, b) => b.chosen - a.chosen || b.i - a.i)) {
    const x = p[0] + BODIES[i].size + 9, y = p[1] - 9;
    const wide = ctx.measureText(BODIES[i].name).width;
    if (y < 8 || y > height - 8 || x + wide > width) continue;
    if (written.some((w) => x < w.x + w.wide + 4 && x + wide + 4 > w.x && Math.abs(y - w.y) < 17)) continue;
    written.push({ x, y, wide });
    ctx.fillStyle = chosen ? BONE : DUST;
    ctx.fillText(BODIES[i].name, x, y);
  }
  solar.targets = discs.map(({ i, p }) => ({ i, x: p[0], y: p[1] }));
}

/** Zooms so the chosen orbit fills the plate, and lets fitStretch pick a stretch that makes its gap visible. */
function choose(body, instant) {
  solar.body = body;
  for (const b of $("bodies").querySelectorAll("button")) b.setAttribute("aria-pressed", b.dataset.body === String(body));
  solar.goal = reach() / (orbit(body) * (1 + (BODIES[body].e || 0.03))); // room for its furthest point
  if (instant || calm.matches) solar.scale = solar.goal;
  solar.chosenStretch = false;
  fitStretch();
  drawChart();
}

/** Radius in km, from Kepler's third law. */
const orbit = (body) => (body === MOON ? 4.0e5 : 1.496e8 * BODIES[body].period ** (2 / 3));

function fitStretch() {
  let gap = 0;
  for (let y = 0; y <= ready(); y += 0.25) {
    const e = place("einstein", solar.body, y), n = place("newton", solar.body, y);
    gap = Math.max(gap, Math.hypot(e[0] - n[0], e[1] - n[1], e[2] - n[2]));
  }
  if (gap > 0) setStretch(Math.round(3 * Math.log10((0.35 * orbit(solar.body)) / gap)));
}

/** Steps through 1, 2, 5, 10, 20, 50 and so on, up to a thousand million. */
function setStretch(step) {
  const n = clamp(step, 0, 27);
  solar.stretch = [1, 2, 5][n % 3] * 10 ** Math.floor(n / 3);
  $("stretch").value = n;
  $("stretch-out").value = n === 0 ? "to scale" : `${solar.stretch.toLocaleString("en-GB")} times larger`;
  $("stretch").setAttribute("aria-valuetext", $("stretch-out").value);
}

const km = (x) => (x < 0.1 ? `${Math.round(x * 1000)} m` : x < 10 ? `${x.toFixed(1)} km` : `${Math.round(x).toLocaleString("en-GB")} km`);
const dateAt = (years) => new Date(J2000 + years * YEAR_SECONDS * 1000).toLocaleDateString("en-GB", { day: "numeric", month: "long", year: "numeric", timeZone: "UTC" });

function readSolar() {
  $("when").textContent = dateAt(solar.time);
  const year = Math.min(Math.floor(solar.time + 1e-9), ready());
  const name = solar.body === MOON ? "the Moon" : BODIES[solar.body].name;
  if (year < 1) {
    say(ready() < 1 ? "Working out thirty years of orbits, twice." : `Both start from NASA’s positions for 1 January 2000. Watch ${name}.`, "Planets are drawn larger than life.");
    return;
  }
  const [n, e] = ["newton", "einstein"].map((m) => km(solar.errors[m][year][solar.body]));
  const about = solar.body === MOON
    ? "Measured from Earth, where relativity hardly matters. The rest is probably what this model leaves out, such as Earth’s shape and tides."
    : solar.body > MOON ? "Measured at the shared centre of the planet and its moons." : "";
  // NASA's file was fetched in December 2026, so comparisons from 2027 on are with its forecast.
  say(`On ${dateAt(year)}, Newton puts ${name} <b class="newton">${n}</b> from NASA’s position. With Einstein’s correction, <b class="einstein">${e}</b>.`,
    `${about} Compared every 365.25 days. ${year >= 27 ? "NASA’s position for this date is a forecast. " : ""}Planets are drawn larger than life.`.trim());
}

/* ---------- three bodies ---------- */

const PRESETS = {
  burrau: { time: 70, masses: [3, 4, 5], trail: 5 },
  eight: { time: 63.2591398, masses: [1, 1, 1], trail: 4.2 },
};
const chaos = {
  preset: "burrau", nudge: 1e-4, time: 0, id: 0, run: null, zoom: 1,
  frame: null, // smoothed [x, y, half-size] of what the camera shows
};

function askChaos() {
  const p = PRESETS[chaos.preset];
  chaos.id++;
  Object.assign(chaos, { run: null, frame: null }); // never show an old run beside new settings
  failures.chaos = "";
  drawChart();
  chaosWorker.postMessage({ type: "chaos", id: chaos.id, preset: chaos.preset, nudge: chaos.nudge, time: p.time, dt: 0.005 });
}

function receiveChaos(m) {
  if (m.id !== chaos.id) return;
  // One value per sample, for the chart: the largest distance between a body and its copy.
  const gap = new Float64Array(m.count);
  for (let k = 0; k < m.count; k++) {
    for (let b = 0; b < 3; b++) {
      const o = k * 6 + b * 2;
      gap[k] = Math.max(gap[k], Math.hypot(m.original[o] - m.nudged[o], m.original[o + 1] - m.nudged[o + 1]));
    }
  }
  chaos.run = { ...m, gap };
  chaos.frame = null;
  drawChart();
}

function chaosPoint(array, body, sample) {
  const n = clamp(Math.floor(sample), 0, chaos.run.count - 2), f = clamp(sample - n, 0, 1), a = n * 6 + body * 2;
  return [lerp(array[a], array[a + 6], f), lerp(array[a + 1], array[a + 7], f)];
}

function drawChaos(seconds) {
  const { run } = chaos;
  if (!run) return;
  const p = PRESETS[chaos.preset], s = chaos.time / run.dt;
  const first = Math.max(0, Math.floor(s - p.trail / run.dt));

  // Keep the recent path of both copies in view, easing towards the frame that fits it.
  let [x0, x1, y0, y1] = [Infinity, -Infinity, Infinity, -Infinity];
  for (let k = Math.max(first, Math.floor(s - 1.5 / run.dt)); k <= s; k += 8) {
    for (const array of [run.original, run.nudged]) for (let b = 0; b < 3; b++) {
      const x = array[k * 6 + b * 2], y = array[k * 6 + b * 2 + 1];
      x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y);
    }
  }
  const want = [(x0 + x1) / 2, (y0 + y1) / 2, Math.max((x1 - x0) / 2, (y1 - y0) / 2, 0.8) * 1.15];
  const ease = chaos.frame && !calm.matches ? 1 - Math.exp(-seconds * 2.2) : 1;
  chaos.frame = want.map((w, k) => lerp(chaos.frame ? chaos.frame[k] : w, w, ease));
  const scale = (reach() / chaos.frame[2]) * chaos.zoom, [cx, cy] = centre();
  const to = ([x, y]) => [cx + (x - chaos.frame[0]) * scale, cy - (y - chaos.frame[1]) * scale];

  const copies = [[run.nudged, NEWTON], [run.original, EINSTEIN]];
  for (const [array, colour] of copies) {
    for (let b = 0; b < 3; b++) {
      const points = [];
      for (let k = first; k < s; k += 2) points.push(to([array[k * 6 + b * 2], array[k * 6 + b * 2 + 1]]));
      points.push(to(chaosPoint(array, b, s)));
      if (points.length > 1) trace(points, colour, 1.5, 0, 0.9);
    }
  }
  ctx.font = "italic 17px Garamond, Georgia, serif";
  ctx.textBaseline = "middle";
  const written = [];
  for (const [array, colour] of copies) {
    for (let b = 0; b < 3; b++) {
      const [x, y] = to(chaosPoint(array, b, s)), r = 5.2 * Math.cbrt(p.masses[b]);
      dot(x, y, r, colour);
      if (array !== run.original || chaos.preset !== "burrau") continue;
      // The tight pair at the end would write one name over the other, so the second goes below.
      const low = written.some((w) => Math.abs(w[0] - x) < 70 && Math.abs(w[1] - y) < 20);
      written.push([x, y]);
      ctx.fillStyle = BONE;
      ctx.fillText(`mass ${p.masses[b]}`, x + r + 7, low ? y + 14 : y - 8);
    }
  }
}

const SUPER = { "-": "⁻", 0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵", 6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹" };
const power = (n) => `10${String(n).replace(/./g, (c) => SUPER[c])}`;
/** 0.0412 as "0.041", and anything smaller than a thousandth as a power of ten. */
const small = (x) => {
  if (x === 0) return "0";
  if (x >= 0.001) return x >= 10 ? x.toFixed(0) : x.toPrecision(2);
  const [m, e] = x.toExponential(1).split("e");
  return m === "1.0" ? power(+e) : `${m} × ${power(+e)}`;
};

function readChaos() {
  $("when").textContent = `Time ${chaos.time.toFixed(1)}`;
  if (!chaos.run) return say("Working out both copies.", "");
  const s = chaos.time / chaos.run.dt, { original, nudged } = chaos.run;
  const gap = Math.max(...[0, 1, 2].map((b) => {
    const [p, q] = [chaosPoint(original, b, s), chaosPoint(nudged, b, s)];
    return Math.hypot(p[0] - q[0], p[1] - q[1]);
  }));
  const start = small(chaos.run.nudge);
  const claim = `The <span class="einstein">violet</span> and <span class="newton">amber</span> copies started <b>${start}</b> apart. Now they are <b>${small(gap)}</b> apart.`;
  // Checked against runs with half the step: from 10⁻⁵ up, the gap agrees closely to time 60 and to about a third at 70.
  const note = chaos.preset === "eight"
    ? "This orbit is stable in shape, but the copies slowly fall out of step, so the gap still grows."
    : chaos.time > 60
      ? "Past time 60, calculation error shows as well. Trust the rough size of the gap, not the exact paths."
      : "For scale, the bodies start 3, 4 and 5 apart.";
  say(claim, note);
}

/* ---------- words, timeline, playback ---------- */

let said = "";
function say(claim, note) {
  if (said === claim + note) return;
  said = claim + note;
  $("claim").innerHTML = claim; // built only from numbers and names in this file
  $("note").textContent = note;
}

const SPEEDS = {
  solar: [["A week a second", 7 / 365.25], ["A month a second", 1 / 12], ["A year a second", 1], ["Three years a second", 3]],
  chaos: [["Quarter speed", 0.25], ["Normal", 1], ["Double", 2], ["Five times", 5]],
};
const speeds = { solar: 1, chaos: 1 };
const length = () => (view === "solar" ? YEARS : PRESETS[chaos.preset].time);
const current = () => (view === "solar" ? solar : chaos);
const available = () => (view === "solar" ? Math.max(0, ready()) : length());

const chart = { left: 0, right: 0 };

function drawChart() {
  const svg = $("chart"), w = svg.clientWidth, h = svg.clientHeight;
  if (!w) return;
  const T = length(), top = 8, bottom = h - 22, left = 74, right = w - 92;
  Object.assign(chart, { left, right });
  $("scrub").style.left = `${left}px`;
  $("scrub").style.width = `${right - left}px`;
  $("scrub").max = T;

  const series = [];
  if (view === "solar") {
    for (const m of ["newton", "einstein"]) {
      const points = [];
      for (let y = 1; y <= solar.years[m]; y++) points.push([y, Math.log10(Math.max(1e-3, solar.errors[m][y][solar.body]))]);
      series.push({ name: m, label: m === "newton" ? "Newton" : "Einstein", points });
    }
    $("scale-name").textContent = solar.body === MOON ? "The Moon’s distance from NASA’s position, seen from Earth" : `${BODIES[solar.body].name}’s distance from NASA’s position`;
  } else $("scale-name").textContent = "Largest distance between a body and its copy";
  if (view === "chaos" && chaos.run) {
    const { gap, count, dt, nudge } = chaos.run, points = [], bucket = Math.ceil(count / 700);
    for (let k = 0; k < count; k += bucket) {
      let top = k;
      for (let j = k; j < Math.min(count, k + bucket); j++) if (gap[j] > gap[top]) top = j;
      const g = gap[top];
      points.push([top * dt, Math.log10(Math.max(g, nudge * 1e-2, 1e-14))]);
    }
    series.push({ name: "newton", label: "Gap", points });
  }

  const all = series.flatMap((s) => s.points.map((p) => p[1]));
  let lo = Math.floor(all.length ? Math.min(...all) : 0), hi = Math.ceil(all.length ? Math.max(...all) : 4);
  if (hi - lo < 2) hi = lo + 2;
  const X = (t) => left + (t / T) * (right - left), Y = (v) => bottom - ((v - lo) / (hi - lo)) * (bottom - top);
  let out = "";
  const every = Math.max(1, Math.ceil((hi - lo) / 4));
  for (let v = lo; v <= hi; v += every) {
    const label = view === "solar" ? (v < 0 ? `${10 ** v} km` : `${(10 ** v).toLocaleString("en-GB")} km`) : v >= -2 ? `${+(10 ** v).toFixed(2)}` : power(v);
    out += `<line class="grid" x1="${left}" x2="${right}" y1="${Y(v)}" y2="${Y(v)}"/><text x="${left - 10}" y="${Y(v) + 4}" text-anchor="end">${label}</text>`;
  }
  const ticks = view === "solar" ? (narrow ? [0, 10, 20, 30] : [0, 5, 10, 15, 20, 25, 30]) : Array.from({ length: Math.floor(T / 10) + 1 }, (_, k) => k * 10);
  for (const t of ticks) out += `<text x="${X(t)}" y="${h - 3}" text-anchor="middle">${view === "solar" ? 2000 + t : t}</text>`;
  // Keep the two names apart when their lines end close together.
  const ends = series.map((s) => (s.points.length ? Y(s.points[s.points.length - 1][1]) + 5 : 0));
  const short = 16 - Math.abs(ends[0] - ends[1]);
  if (short > 0) {
    const first = ends[0] <= ends[1] ? 0 : 1;
    ends[first] -= short / 2;
    ends[1 - first] += short / 2;
  }
  for (const [k, s] of series.entries()) {
    if (!s.points.length) continue;
    const last = s.points[s.points.length - 1];
    out += `<path class="${s.name}" d="M${s.points.map((p) => `${X(p[0]).toFixed(1)} ${Y(p[1]).toFixed(1)}`).join("L")}"/>`;
    out += `<text class="${s.name}" x="${X(last[0]) + 10}" y="${ends[k]}">${s.label}</text>`;
  }
  svg.innerHTML = `${out}<line id="head" class="head" y1="${top - 4}" y2="${bottom + 4}"/>`;
}

function moveHead() {
  const head = $("head"), t = current().time;
  if (!head) return;
  const x = lerp(chart.left, chart.right, t / length());
  head.setAttribute("x1", x);
  head.setAttribute("x2", x);
  $("scrub").value = t;
  $("scrub").setAttribute("aria-valuetext", $("when").textContent);
}

function setPlaying(on) {
  playing = on;
  $("play").textContent = on ? "Pause" : "Play";
}

function show(next) {
  view = next;
  document.body.dataset.view = next;
  for (const b of document.querySelectorAll("nav button")) b.setAttribute("aria-pressed", b.dataset.view === next);
  sky.setAttribute("aria-label", next === "solar" ? "The planets moving around the Sun" : "Two copies of three bodies pulling on each other");
  $("speed").innerHTML = SPEEDS[next].map(([name], k) => `<option value="${k}">${name}</option>`).join("");
  $("speed").value = speeds[next];
  if (next === "chaos" && !chaos.run) askChaos();
  drawChart();
}

function resize() {
  const ratio = Math.min(devicePixelRatio || 1, 2), old = reach();
  narrow = SMALL.matches;
  width = sky.clientWidth;
  height = sky.clientHeight;
  sky.width = Math.round(width * ratio);
  sky.height = Math.round(height * ratio);
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  if (old > 0) solar.scale = solar.goal = solar.goal * (reach() / old);
  drawChart();
}

let last = performance.now();
function frame(now) {
  const seconds = Math.min(0.1, (now - last) / 1000), it = current();
  last = now;
  if (playing && (view === "solar" ? ready() > 0 : chaos.run)) {
    it.time = Math.min(available(), it.time + seconds * SPEEDS[view][speeds[view]][1]);
    if (it.time >= length()) setPlaying(false);
  }
  ctx.clearRect(0, 0, width, height);
  if (view === "solar") {
    solar.scale *= (solar.goal / solar.scale) ** (1 - Math.exp(-seconds * 5));
    if (solar.years.einstein >= 0) drawSolar();
    readSolar();
  } else {
    drawChaos(seconds);
    readChaos();
  }
  $("problem").textContent = failures[view];
  $("problem").hidden = !failures[view];
  moveHead();
  requestAnimationFrame(frame);
}

/* ---------- input ---------- */

for (const [i, body] of BODIES.entries()) {
  if (i === 0) continue;
  const b = Object.assign(document.createElement("button"), { type: "button", textContent: body.name });
  b.dataset.body = i;
  b.addEventListener("click", () => choose(i));
  $("bodies").append(b);
}
for (const b of document.querySelectorAll("nav button")) b.addEventListener("click", () => show(b.dataset.view));
for (const b of $("presets").querySelectorAll("button")) b.addEventListener("click", () => {
  chaos.preset = b.dataset.preset;
  for (const o of $("presets").querySelectorAll("button")) o.setAttribute("aria-pressed", o === b);
  Object.assign(chaos, { time: 0, zoom: 1 });
  askChaos();
  setPlaying(!calm.matches);
});
$("stretch").addEventListener("input", (e) => {
  solar.chosenStretch = true;
  setStretch(+e.target.value);
});
$("nudge").addEventListener("input", (e) => {
  chaos.nudge = 10 ** +e.target.value;
  $("nudge-out").value = small(chaos.nudge);
  e.target.setAttribute("aria-valuetext", $("nudge-out").value);
  askChaos();
});
$("speed").addEventListener("change", (e) => (speeds[view] = +e.target.value));
$("scrub").addEventListener("input", (e) => {
  setPlaying(false);
  current().time = clamp(+e.target.value, 0, available());
});
$("play").addEventListener("click", () => {
  if (!playing && current().time >= length()) current().time = 0;
  setPlaying(!playing);
});

let steep = null;
$("flat").addEventListener("click", () => {
  const flat = steep === null;
  if (flat) steep = solar.pitch;
  solar.pitch = flat ? Math.PI / 2 : steep;
  if (!flat) steep = null;
  $("flat").setAttribute("aria-pressed", flat);
});

const pointers = new Map();
let travelled = 0;
const zoom = (factor) => {
  if (view === "solar") solar.goal = clamp(solar.goal * factor, (0.5 * reach()) / orbit(9), 5e-3);
  else chaos.zoom = clamp(chaos.zoom * factor, 0.2, 30);
};
const turn = (dx, dy) => {
  if (view !== "solar") return;
  solar.yaw += dx * 0.006;
  solar.pitch = clamp(solar.pitch + dy * 0.006, 0.02, Math.PI / 2);
  steep = null;
  $("flat").setAttribute("aria-pressed", false);
};
sky.addEventListener("pointerdown", (e) => {
  sky.setPointerCapture(e.pointerId);
  pointers.set(e.pointerId, [e.clientX, e.clientY]);
  if (pointers.size === 1) travelled = 0;
});
sky.addEventListener("pointermove", (e) => {
  const was = pointers.get(e.pointerId);
  if (!was) return;
  const spread = () => { const [a, b] = [...pointers.values()]; return Math.hypot(a[0] - b[0], a[1] - b[1]); };
  const before = pointers.size === 2 ? spread() : 0;
  pointers.set(e.pointerId, [e.clientX, e.clientY]);
  const [dx, dy] = [e.clientX - was[0], e.clientY - was[1]];
  travelled += Math.abs(dx) + Math.abs(dy);
  if (pointers.size === 2) zoom(spread() / Math.max(1, before));
  else if (travelled > 4) turn(dx, dy);
});
sky.addEventListener("pointerup", (e) => {
  if (travelled <= 4 && view === "solar" && solar.targets) {
    const near = solar.targets.filter((t) => t.i > 0).map((t) => ({ ...t, d: Math.hypot(t.x - e.offsetX, t.y - e.offsetY) })).sort((a, b) => a.d - b.d)[0];
    if (near && near.d < 24) choose(near.i);
  }
});
for (const type of ["pointerup", "pointercancel"]) sky.addEventListener(type, (e) => pointers.delete(e.pointerId));
sky.addEventListener("wheel", (e) => {
  e.preventDefault();
  zoom(Math.exp(-e.deltaY * (e.deltaMode ? 0.05 : 0.0015)));
}, { passive: false });
sky.addEventListener("keydown", (e) => {
  const act = { ArrowLeft: () => turn(-12, 0), ArrowRight: () => turn(12, 0), ArrowUp: () => turn(0, 12), ArrowDown: () => turn(0, -12), "+": () => zoom(1.2), "=": () => zoom(1.2), "-": () => zoom(1 / 1.2), " ": () => $("play").click() }[e.key];
  if (!act) return;
  e.preventDefault();
  act();
});
addEventListener("resize", resize);

/* ---------- engine ---------- */

function engine(owner) {
  const worker = new Worker(new URL("worker.js", import.meta.url), { type: "module" });
  worker.addEventListener("error", () => (failures[owner] = "The engine did not start. Run web/build.sh, then open the page through web/serve.sh."));
  worker.addEventListener("message", ({ data: m }) => {
    if (m.type === "error" && (owner === "solar" || m.id === chaos.id)) {
      failures[owner] = `The calculation stopped: ${m.message}`;
      if (view === owner) setPlaying(false);
    }
    if (m.type === "chaos") receiveChaos(m);
    if (m.type === "solar") {
      solar.data[m.model].set(m.states, m.year === 0 ? 0 : ((m.year - 1) * PER_YEAR + 1) * 60);
      solar.errors[m.model][m.year] = m.errors;
      solar.years[m.model] = m.year;
      if (view === "solar") drawChart();
    }
    if (m.type === "solar-done") { if (!solar.chosenStretch) fitStretch(); } // the full gap is known now
  });
  return worker;
}

resize();
const solarWorker = engine("solar"), chaosWorker = engine("chaos"); // two, so neither view waits for the other
solarWorker.postMessage({ type: "solar" });
$("nudge-out").value = small(chaos.nudge);
setStretch(9);
setPlaying(playing);
show("solar");
choose(1, true);
requestAnimationFrame(frame);
