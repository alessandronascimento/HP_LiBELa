"""Static figures and an annealing movie, in matplotlib."""

from __future__ import annotations

import matplotlib.pyplot as plt
import torch
from matplotlib.animation import FuncAnimation
from matplotlib.colors import ListedColormap
from matplotlib.patches import Circle, Rectangle

from .anneal import AnnealResult
from .lattice import EMPTY, WALL, WATER
from .scan import Microstates
from .thermo import binding_thermodynamics, density_of_states, thermodynamics

BLUE, RED, DARK, ORANGE, TEAL = "#2166AC", "#B2182B", "#4D4D4D", "#C75B12", "#0B7A75"
_STYLE = {"font.size": 9, "axes.titlesize": 9, "axes.spines.top": False, "axes.spines.right": False}
_SITE = {0: (DARK, "H"), 1: (BLUE, "+"), 2: (RED, "\N{MINUS SIGN}")}
_STATE = {WALL: ("#9A9A9A", ""), 2: ("#A9C9E6", "+"), -2: ("#EFB3AE", "\N{MINUS SIGN}")}


def _num(x: float) -> str:
    return f"{x:.2f}".replace("-", "\N{MINUS SIGN}")


def draw_lattice(ax, states: Microstates, values=None, cmap="viridis", label=None, limits=None):
    """Receptor cells, with an optional (H, W) map of `values` under the free ones."""
    h, w = states.lattice.shape
    if values is not None:
        shown = torch.where(torch.isfinite(values), values, torch.nan)
        lo, hi = limits or (None, None)
        image = ax.imshow(shown, cmap=cmap, vmin=lo, vmax=hi)
        ax.figure.colorbar(image, ax=ax, label=label, shrink=0.8)
    else:
        ax.imshow(torch.zeros(h, w), cmap=ListedColormap(["white"]))
    for r, row in enumerate(states.lattice.grid.tolist()):
        for c, state in enumerate(row):
            if state == WATER:
                ax.text(c - 0.3, r - 0.18, "w", ha="center", va="center", color=TEAL, fontsize=6)
            elif state != EMPTY:
                color, sign = _STATE[state]
                ax.add_patch(Rectangle((c - 0.5, r - 0.5), 1, 1, fc=color, ec="white", lw=0.5))
                ax.text(c, r, sign, ha="center", va="center")
    ax.set(xticks=range(w), yticks=range(h), xlabel="Column", ylabel="Row")
    ax.tick_params(length=0)


def draw_ligand(ax, states: Microstates, cells):
    """The ligand on `cells` (sites, 2): a line through its sites, in chain order."""
    rows, cols = zip(*cells.tolist())
    artists = ax.plot(cols, rows, color="black", lw=2.5, zorder=3)
    for r, c, kind in zip(rows, cols, states.ligand.types):
        color, name = _SITE[kind]
        artists.append(ax.add_patch(Circle((c, r), 0.32, fc=color, ec="black", zorder=4)))
        artists.append(
            ax.text(c, r, name, color="white", ha="center", va="center", weight="bold", zorder=5)
        )
    return artists


@plt.rc_context(_STYLE)
def overview(states: Microstates, temperature: float = 300.0, t_range=(25.0, 1500.0)):
    """Lowest-energy pose, energy and occupancy maps, and binding thermodynamics."""
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.6), layout="constrained")
    ground = states.ground_states()
    lowest = float(states.energies.min())
    here = binding_thermodynamics(states, temperature)

    draw_lattice(axes[0, 0], states)
    draw_ligand(axes[0, 0], states, states.cells[ground[0]])
    count = f"1 of {len(ground)} poses" if len(ground) > 1 else "one pose"
    axes[0, 0].set_title(f"Lowest energy: {_num(lowest)} kcal/mol ({count})")

    draw_lattice(axes[0, 1], states, states.best_energy_map(), "Blues_r", "Energy (kcal/mol)")
    axes[0, 1].set_title("Best energy of any pose on a cell")

    covered = states.occupancy(temperature).sum(0)
    covered[states.lattice.grid == WALL] = torch.nan
    draw_lattice(axes[0, 2], states, covered, "Greens", "Probability", (0, 1))
    axes[0, 2].set_title(f"Chance a cell is covered at {temperature:g} K")

    T = torch.linspace(*t_range, 200, dtype=torch.float64)
    b = binding_thermodynamics(states, T)
    curves = [(b.dF, "ΔF", "black", "-"), (b.dU, "ΔU", BLUE, "--"), (b.minus_TdS, "−TΔS", ORANGE, ":")]
    for y, name, color, style in curves:
        axes[1, 0].plot(T, y, style, color=color, lw=2, label=name)
    axes[1, 0].axhline(0, color="0.75", lw=0.8, zorder=0)
    axes[1, 0].set(xlabel="Temperature (K)", ylabel="Binding (kcal/mol)")
    axes[1, 0].set_title(f"ΔF = {_num(float(here.dF))} kcal/mol at {temperature:g} K")
    axes[1, 0].legend(frameon=False)

    axes[1, 1].plot(T, b.Cv * 1000, color="black", lw=2)
    axes[1, 1].set(xlabel="Temperature (K)", ylabel="Heat capacity (cal/mol/K)")
    axes[1, 1].set_title("Heat capacity of the bound ligand")

    levels, g = density_of_states(states)
    p = g * torch.exp(-levels / float(here.F / -here.lnQ) - here.lnQ)
    axes[1, 2].vlines(levels, 0.5, g, color="0.6", lw=2)
    axes[1, 2].plot(levels, g, "o", color=DARK, ms=5, label="Microstates")
    axes[1, 2].set(yscale="log", ylim=(0.5, None), xlabel="Energy (kcal/mol)", ylabel="Microstates")
    twin = axes[1, 2].twinx()
    twin.plot(levels, p, "s", mfc="none", color=ORANGE, ms=6, label=f"Population at {temperature:g} K")
    twin.set(ylim=(-0.03, 1.05), ylabel="Population")
    twin.spines["right"].set_visible(True)
    handles = [axes[1, 2].lines[0], twin.lines[0]]
    axes[1, 2].legend(handles, [a.get_label() for a in handles], frameon=False,
                      loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=2)
    return fig


@plt.rc_context(_STYLE)
def annealing(states: Microstates, runs: dict[str, AnnealResult]):
    """Annealing against the exact result: energy per stage, and chains that end lowest."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4.2), layout="constrained")
    lowest = float(states.energies.min())
    T = torch.cat([r.temperatures for r in runs.values()]).unique()
    exact = thermodynamics(states.energies, T)
    left.plot(T, exact.U, color="black", lw=2, label="Exact ⟨E⟩")
    left.axhline(lowest, color="0.6", ls="--", lw=1, label="Exact minimum", zorder=0)
    exact_end = []
    for (name, run), marker, color in zip(runs.items(), "osD^v", (ORANGE, BLUE, RED, DARK, "#762A83")):
        left.plot(run.temperatures, run.mean_energy, marker, color=color, ms=4, mfc="none", label=name)
        p, lo, hi = run.success(lowest)
        right.errorbar([p], [name], xerr=[[p - lo], [hi - p]], fmt=marker, color=color, capsize=3)
        last = thermodynamics(states.energies, run.temperatures[-1])
        exact_end.append(float(len(states.ground_states()) * torch.exp(-lowest * last.lnQ / -last.F - last.lnQ)))
    right.plot(exact_end, list(runs), "|", color="black", ms=16, mew=2, label="Exact, at the last temperature")
    left.set(xscale="log", xlabel="Temperature (K), cooling runs right to left", ylabel="Energy (kcal/mol)")
    ticks = [t for t in (10, 20, 50, 100, 200, 500, 1000, 2000) if T.min() <= t <= T.max()]
    left.set_xticks(ticks, [str(t) for t in ticks])
    left.minorticks_off()
    left.set_title("Mean energy while cooling")
    fig.legend(*left.get_legend_handles_labels(), frameon=False, ncols=3, loc="outside lower center")
    right.set(xlim=(-0.03, 1.05), xlabel="Fraction of chains (95 % interval)")
    right.margins(y=0.35)
    right.invert_yaxis()
    right.set_title("Chains that end in a lowest-energy pose")
    right.legend(frameon=False, loc="lower left")
    return fig


@plt.rc_context(_STYLE)
def annealing_movie(states: Microstates, run: AnnealResult, frames: int = 150) -> FuncAnimation:
    """Chain 0 on the lattice. Save with `.save("run.gif", writer="pillow", fps=15)`."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.5, 3.8), layout="constrained")
    draw_lattice(left, states)
    steps = len(run.trace_energy)
    right.plot(run.trace_energy, color="0.8", lw=0.8)
    right.axhline(float(states.energies.min()), color="0.5", ls="--", lw=1)
    right.set(xlabel="Step", ylabel="Energy (kcal/mol)")
    (dot,) = right.plot([], [], "o", color=ORANGE)
    picks = torch.linspace(0, steps - 1, min(frames, steps)).long().tolist()
    per_stage = steps // len(run.temperatures)
    current = []

    def show(step):
        while current:
            current.pop().remove()
        state, row, col = run.trace_pose[step].tolist()
        cells = states.ligand.offsets[state] + torch.tensor([row, col])
        current.extend(draw_ligand(left, states, cells))
        dot.set_data([step], [float(run.trace_energy[step])])
        left.set_title(f"{float(run.temperatures[step // per_stage]):.0f} K")
        return [*current, dot]

    return FuncAnimation(fig, show, frames=picks, interval=60)
