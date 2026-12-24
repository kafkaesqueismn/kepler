# Kepler

Orbital mechanics from first principles in Rust, with no dependencies. Start from NASA's positions for the planets on
1 January 2000, run 30 years, and see how close you land.

| distance from JPL's position after 30 years | Newton | with general relativity |
|---|---|---|
| Mercury | 5,319 km | 1.3 km |
| Earth | 1,827 km | 4.1 km |
| Mars | 1,418 km | 10.5 km |

These are converged: halving the 16,000 steps a year moves Mercury by 1 km and the others here by under 100 m.

![Distance from JPL over 30 years](docs/figures/kepler-solar.svg)

Mercury's perihelion turns by 42.98 arcseconds a century in the simulation. Theory says 42.98.

## Run it

    cargo run --release -- all

or one of `integrators`, `solar`, `mercury`, `chaos`, `cluster`, `mars`. Each prints a summary, and all but `mercury` write CSV to `out/`.
`python3 tools/figures.py` then redraws the figures (needs matplotlib).

| module | what it does | how it is checked |
|---|---|---|
| `integrator` | Euler, symplectic Euler, Verlet, RK4, Yoshida 4 | measured order of convergence matches theory |
| `orbit` | Kepler's equation, elements, universal variables | against fine-step integration, all three conics |
| `solar`, `gravity` | ten bodies, first post-Newtonian term from the Sun | against JPL Horizons |
| `barnes_hut` | threaded octree, O(n log n) | converges to direct summation |
| `chaos` | variational equations, Lyapunov exponents | against the exact L4 eigenvalue and symplectic form |
| `lambert` | transfer orbits, Earth-Mars search | propagating the answer reaches the target |

![Energy error of five integrators](docs/figures/kepler-energy.svg)
![Earth to Mars transfers](docs/figures/kepler-porkchop.svg)

## In the browser

    rustup target add wasm32-unknown-unknown   # once
    web/build.sh && web/serve.sh               # http://127.0.0.1:8741

The same Rust code, compiled to WebAssembly, runs 30 years under Newton and under Einstein in a few seconds and draws both.
A second view starts two copies of a three-body system slightly apart and shows how far they drift. The gap between orbits
is magnified, by the amount the page states, because at true scale it is far too small to see. `node web/test.mjs` checks
the engine. There are no JavaScript dependencies.

## Limits

- Planets are points. Earth's shape, tides and asteroids are missing, and the Moon ends 474 km out. Seen from Earth it is 477 km out, or 480 km without relativity:
  the correction fixes the path Earth and Moon share around the Sun, not the Moon's orbit around Earth.
- JPL's ephemeris is itself a fitted model, and a prediction for future dates.
- Burrau's three-body problem is chaotic: positions are good to about t = 50, not t = 70.
- The cluster benchmark compares one thread of direct summation with a tree on all threads.
- The Mars search samples a 3-day grid and is heliocentric only. It ignores launch, landing and planetary gravity on the ship.

## Credits

Reference vectors: NASA JPL Horizons. GM values: JPL DE440. `tools/fetch_horizons.sh` rebuilds the data.

## Licence

The code is under the [MIT licence](LICENSE). The fonts in `web/fonts` keep their own licence.
