# Kepler

Orbital mechanics from first principles in Rust, with no dependencies. Start from NASA's positions for the planets on
1 January 2000, run 30 years, and see how close you land.

| distance from JPL's position after 30 years | Newton | with general relativity |
|---|---|---|
| Mercury | 5,353 km | 33 km |
| Earth | 1,829 km | 2 km |
| Mars | 1,418 km | 11 km |

![Distance from JPL over 30 years](docs/figures/kepler-solar.svg)

Mercury's perihelion turns by 42.98 arcseconds a century in the simulation. Theory says 42.98.

## Run it

    cargo run --release -- all

or one of `integrators`, `solar`, `mercury`, `chaos`, `cluster`, `mars`. Each prints a summary and writes CSV to `out/`.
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

## Limits

- Planets are points. Earth's shape, tides and asteroids are missing, and the Moon ends 231 km out.
- JPL's ephemeris is itself a fitted model, and a prediction for future dates.
- Burrau's three-body problem is chaotic: positions are good to about t = 50, not t = 70.
- The cluster benchmark compares one thread of direct summation with a tree on all threads.
- The Mars search is heliocentric only. It ignores launch, landing and planetary gravity on the ship.

## Credits

Code written by Claude (Anthropic) and GPT-6.3 Astra (OpenAI), each reviewing the other.
Reference vectors: NASA JPL Horizons. GM values: JPL DE440. `tools/fetch_horizons.sh` rebuilds the data.
