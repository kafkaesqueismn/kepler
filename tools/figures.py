#!/usr/bin/env python3
"""Draws docs/figures/*.svg from out/*.csv. Run `kepler all` first. Needs matplotlib."""
import csv
from datetime import date, timedelta
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "figures"
INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
METHODS = {
    "euler": BLUE, "symplectic-euler": ORANGE, "verlet": AQUA, "rk4": YELLOW, "yoshida4": MAGENTA,
}
plt.rcParams.update({
    "figure.figsize": (8, 4.8), "figure.constrained_layout.use": True, "font.size": 11,
    "text.color": INK, "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.edgecolor": AXIS, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "axes.axisbelow": True, "axes.titlelocation": "left",
    "axes.titlesize": 13, "axes.titlecolor": INK, "lines.linewidth": 2, "legend.frameon": False,
    "svg.hashsalt": "kepler",
})


def rows(name):
    with open(ROOT / "out" / f"{name}.csv") as f:
        return list(csv.DictReader(f))


def pick(data, x, y, **where):
    chosen = [r for r in data if all(r[k] == v for k, v in where.items())]
    return [float(r[x]) for r in chosen], [float(r[y]) for r in chosen]


def end_label(ax, x, y, text, dy=0):
    ax.annotate(text, (x[-1], y[-1]), xytext=(6, dy), textcoords="offset points", va="center", fontsize=10)


def save(fig, name):
    fig.savefig(OUT / f"kepler-{name}.svg", metadata={"Date": None})
    plt.close(fig)


def convergence():
    data = rows("convergence")
    fig, ax = plt.subplots()
    for method, colour in METHODS.items():
        x, y = pick(data, "evaluations_per_orbit", "position_error", method=method)
        ax.loglog(x, y, color=colour, marker="o", markersize=4, label=method)
    ax.set(title="Error after one orbit against work done (eccentricity 0.5)",
           xlabel="force evaluations per orbit", ylabel="position error (orbit size = 1)")
    ax.legend(loc="lower left")
    save(fig, "convergence")


def energy():
    data = rows("energy")
    fig, ax = plt.subplots()
    for method, colour in METHODS.items():
        x, y = pick(data, "period", "relative_energy_error", method=method)
        ax.loglog(x, y, color=colour, label=method)
    ax.set(title="Worst energy error in each period (300 steps per period)",
           xlabel="elapsed time (initial orbital periods)", ylabel="relative energy error")
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    save(fig, "energy")


def solar():
    data = rows("solar")
    fig, axes = plt.subplots(1, 3, figsize=(10, 4), sharey=True)
    for ax, body in zip(axes, ["mercury", "earth", "mars"]):
        for model, colour in [("newton", BLUE), ("einstein", ORANGE)]:
            x, y = pick(data, "year", "error_km", model=model, body=body)
            ax.semilogy(x, y, color=colour, label=model.capitalize())
        ax.set(title=body.capitalize(), xlabel="years after 2000")
    axes[0].set_ylabel("distance from JPL's position (km)")
    axes[0].legend(loc="lower right")
    save(fig, "solar")


def orbits(name, title, **limits):
    data = rows(name)
    fig, ax = plt.subplots(figsize=(8, 5))
    for body, colour in zip("012", [BLUE, ORANGE, AQUA]):
        x, y = pick(data, "x", "y", body=body)
        label = f"mass {3 + int(body)}" if name == "burrau" else f"body {int(body) + 1}"
        if name == "figure_eight":  # one shared curve, so show a third of a period each
            x, y = x[: len(x) // 3 + 1], y[: len(y) // 3 + 1]
        ax.plot(x, y, color=colour, linewidth=1 if name == "burrau" else 2, label=label)
        ax.plot(x[0], y[0], "o", color=colour, markersize=8, markeredgecolor="white")
    ax.set(title=title, xlabel="x", ylabel="y", aspect="equal", **limits)
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    save(fig, name.replace("_", "-"))


def divergence():
    x, y = pick(rows("divergence"), "t", "log10_growth")
    fig, ax = plt.subplots()
    ax.plot(x, y, color=BLUE, linewidth=1)
    ax.set(title="Burrau's problem: growth of a tiny initial error",
           xlabel="time", ylabel="growth factor (power of ten)")
    save(fig, "divergence")


def l4():
    data = rows("l4")
    fig, ax = plt.subplots()
    x, y = pick(data, "mass_ratio", "exact")
    ax.plot(x, y, color=BLUE, label="exact eigenvalue")
    x, y = pick(data, "mass_ratio", "measured")
    ax.plot(x, y, "o", color=ORANGE, markersize=6, markeredgecolor="white", label="measured from the orbit")
    ax.axvline(0.0385, color=AXIS, linewidth=1)
    ax.annotate("Routh's critical ratio 0.0385", (0.0385, 0.62), xytext=(6, 0), textcoords="offset points", fontsize=10)
    ax.set(title="Stability of the L4 point", xlabel="lighter body's share of the mass", ylabel="growth rate")
    ax.legend(loc="lower right")
    save(fig, "l4")


def cluster():
    data = rows("cluster")
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    x, y = pick(data, "n", "direct_s", theta="0.5")
    left.loglog(x, y, color=BLUE, marker="o", markersize=5, label="direct, one thread")
    x, y = pick(data, "n", "tree_s", theta="0.5")
    left.loglog(x, y, color=ORANGE, marker="o", markersize=5, label="Barnes-Hut, all threads")
    left.set(title="Time per force evaluation (theta 0.5)", xlabel="bodies", ylabel="seconds")
    left.legend(loc="upper left")
    x, y = pick(data, "theta", "rms_error", n="100000")
    right.semilogy(x, y, color=ORANGE, marker="o", markersize=5)
    right.set(title="Error, 100,000 bodies", xlabel="opening angle theta", ylabel="RMS relative error")
    save(fig, "cluster")


def porkchop():
    data = rows("porkchop")
    cost = {(int(r["depart_day"]), int(r["flight_days"])): float(r["v_inf_depart"]) + float(r["v_inf_arrive"])
            for r in data}
    xs, ys = sorted({k[0] for k in cost}), sorted({k[1] for k in cost})
    grid = [[cost.get((x, y), float("nan")) for x in xs] for y in ys]
    dates = [date(2026, 1, 1) + timedelta(days=x) for x in xs]
    ramp = LinearSegmentedColormap.from_list("blue", ["#0e3d7e", "#257de0", "#84b9f3"])
    fig, ax = plt.subplots(figsize=(9, 5))
    levels = [5.5, 6, 6.5, 7, 8, 9, 10, 12, 15]
    filled = ax.contourf(dates, ys, grid, levels=levels, cmap=ramp)
    best = min(cost, key=cost.get)
    ax.plot(date(2026, 1, 1) + timedelta(days=best[0]), best[1], "o", color=ORANGE, markersize=9, markeredgecolor="white")
    ax.annotate("cheapest", (date(2026, 1, 1) + timedelta(days=best[0]), best[1]), xytext=(10, -4),
                textcoords="offset points", bbox={"facecolor": "white", "edgecolor": "none", "pad": 2})
    fig.colorbar(filled, label="total excess speed (km/s)")
    ax.set(title="Earth to Mars: when to leave and how long to fly", xlabel="departure", ylabel="flight time (days)")
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 7)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    ax.grid(False)
    save(fig, "porkchop")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    convergence()
    energy()
    solar()
    orbits("figure_eight", "The figure eight: each body's first third of a period")
    orbits("burrau", "Burrau's problem, central region (dots mark the start)", xlim=(-6, 6), ylim=(-6, 6))
    divergence()
    l4()
    cluster()
    porkchop()
    print(f"wrote {len(list(OUT.glob('*.svg')))} figures to {OUT}")
