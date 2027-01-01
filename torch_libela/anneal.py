"""Simulated annealing: Metropolis Monte Carlo with a falling temperature.

Many independent chains run side by side as one tensor. The chains never see the
exhaustive list of poses: each step evaluates only the pose it proposes.

Moves, all with symmetric proposal probabilities (so detailed balance holds):
  shift   move the whole ligand by one cell;
  pivot   keep one ligand site in place and draw a new ligand state at random;
  jump    draw state and position uniformly over the lattice (probability `jump`),
          as if the ligand left the plane and came back elsewhere.
Without jumps a chain cannot cross walls, so a separate pocket is out of its reach.
"""

from __future__ import annotations

from dataclasses import dataclass

import torch
import torch.nn.functional as F

from .energy import CHARGE_WATER, GREASE_WATER, EnergyModel
from .lattice import WATER, Lattice
from .ligand import Ligand
from .scan import N_TYPES, covered_water, site_fields
from .thermo import R_CODATA


def geometric_schedule(start: float = 1000.0, end: float = 50.0, stages: int = 40) -> torch.Tensor:
    """Temperatures that fall by a constant factor per stage."""
    if not (start > 0 and end > 0 and stages >= 1):
        raise ValueError("temperatures must be above 0 K and stages at least 1")
    return torch.logspace(0, 1, stages, base=end / start, dtype=torch.float64) * start


@dataclass(frozen=True)
class AnnealResult:
    temperatures: torch.Tensor  # (stages,)
    mean_energy: torch.Tensor  # (stages,) over chains and the steps of a stage
    acceptance: torch.Tensor  # (stages,) accepted fraction
    final_energy: torch.Tensor  # (chains,)
    final_pose: torch.Tensor  # (chains, 3): state, row, column
    best_energy: torch.Tensor  # (chains,) lowest energy each chain visited
    best_pose: torch.Tensor  # (chains, 3)
    trace_energy: torch.Tensor  # (steps,) chain 0
    trace_pose: torch.Tensor  # (steps, 3) chain 0

    def success(self, lowest: float) -> tuple[float, float, float]:
        """Fraction of chains that END in a lowest-energy pose, with its 95 % Wilson interval."""
        n = len(self.final_energy)
        p = float((self.final_energy < lowest + 1e-6).double().mean())
        z = 1.959964
        centre = (p + z * z / (2 * n)) / (1 + z * z / n)
        half = z / (1 + z * z / n) * (p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5
        return p, max(0.0, centre - half), min(1.0, centre + half)


def anneal(
    lattice: Lattice,
    ligand: Ligand | None = None,
    model: EnergyModel | None = None,
    temperatures: torch.Tensor | None = None,
    steps_per_stage: int = 50,
    chains: int = 1000,
    jump: float = 0.05,
    seed: int = 0,
    device: str | torch.device = "cpu",
    gas_constant: float = R_CODATA,
) -> AnnealResult:
    ligand, model = ligand or Ligand(), model or EnergyModel()
    temperatures = geometric_schedule() if temperatures is None else temperatures
    temperatures = torch.as_tensor(temperatures, dtype=torch.float64)
    if not bool((temperatures > 0).all()):
        raise ValueError("temperatures must be above 0 K")
    device = torch.device(device)
    real = torch.float32 if device.type == "mps" else torch.float64
    rng = torch.Generator(device).manual_seed(seed)

    # Energy of one ligand site in each cell; +inf where it is blocked or off the edge.
    fields, blocked = site_fields(lattice.grid[None].to(device), model)
    site_energy = torch.einsum(
        "t,tkhw->khw", model.coefficients.to(device, real), fields[0, :, :N_TYPES].to(real)
    )
    site_energy = torch.where(blocked[0] > 0, torch.inf, site_energy)
    offsets = ligand.offsets.to(device)
    n_states, n_sites, _ = offsets.shape
    h, w = lattice.shape
    pad = 2 * int(offsets.abs().max()) + 1
    site_energy = F.pad(site_energy, (pad,) * 4, value=torch.inf)
    width = w + 2 * pad
    flat = site_energy.reshape(len(site_energy), -1)[list(ligand.types)].flatten()
    base = torch.arange(n_sites, device=device) * site_energy[0].numel()
    shifts = base + offsets[..., 0] * width + offsets[..., 1]  # (states, sites)

    # Water under one ligand site is no longer there for its neighbours in the ligand.
    water = F.pad((lattice.grid == WATER).to(device, real), (pad,) * 4).flatten()
    per_contact = model.coefficients[[CHARGE_WATER, GREASE_WATER]]
    refund = -torch.einsum("k,kso->so", per_contact, covered_water(ligand, model).double())
    refund = refund.to(device, real)
    solvent = bool((refund != 0).any())

    def energy(state, row, col):
        origin = ((row + pad) * width + col + pad)[:, None]
        e = flat[shifts[state] + origin].sum(1)
        if solvent:
            e = e + (refund[state] * water[(shifts - base)[state] + origin]).sum(1)
        return e

    def integers(high):
        return torch.randint(high, (chains,), generator=rng, device=device)

    def uniform():
        return torch.rand(chains, generator=rng, device=device, dtype=real)

    # Start each chain from a random allowed placement, found by rejection.
    state, row, col = integers(n_states), integers(h), integers(w)
    e = energy(state, row, col)
    for _ in range(200 * n_states * h * w):
        bad = torch.isinf(e)
        if not bool(bad.any()):
            break
        state = torch.where(bad, integers(n_states), state)
        row, col = torch.where(bad, integers(h), row), torch.where(bad, integers(w), col)
        e = energy(state, row, col)
    else:
        raise ValueError(f"no allowed start found: does the ligand fit on '{lattice.name}'?")

    best_e, best = e.clone(), torch.stack([state, row, col], 1)
    unit = torch.tensor([[-1, 0], [0, 1], [1, 0], [0, -1]], device=device)
    means, rates, trace_e, trace_pose = [], [], [], []

    for T in temperatures.tolist():
        total = torch.zeros((), device=device, dtype=real)
        accepted = torch.zeros((), device=device, dtype=torch.int64)
        for _ in range(steps_per_stage):
            kind, d = uniform(), unit[integers(4)]
            new, pivot = integers(n_states), integers(n_sites)
            moved = offsets[state, pivot] - offsets[new, pivot]
            is_jump, is_shift = kind < jump, kind >= (1 + jump) / 2
            s2 = torch.where(is_shift, state, new)
            r2 = torch.where(is_jump, integers(h), row + torch.where(is_shift, d[:, 0], moved[:, 0]))
            c2 = torch.where(is_jump, integers(w), col + torch.where(is_shift, d[:, 1], moved[:, 1]))
            e2 = energy(s2, r2, c2)
            # A rejected move counts the old state again, as Metropolis requires.
            take = uniform() < torch.exp((e - e2) / (gas_constant * T))
            state, row, col = (torch.where(take, a, b) for a, b in ((s2, state), (r2, row), (c2, col)))
            e = torch.where(take, e2, e)
            better = e < best_e
            best_e = torch.where(better, e, best_e)
            best = torch.where(better[:, None], torch.stack([state, row, col], 1), best)
            total += e.mean()
            accepted += take.sum()
            trace_e.append(e[0])
            trace_pose.append(torch.stack([state[0], row[0], col[0]]))
        means.append(total / steps_per_stage)
        rates.append(accepted / (steps_per_stage * chains))

    return AnnealResult(
        temperatures,
        torch.stack(means).cpu(), torch.stack(rates).cpu(),
        e.cpu(), torch.stack([state, row, col], 1).cpu(),
        best_e.cpu(), best.cpu(),
        torch.stack(trace_e).cpu(), torch.stack(trace_pose).cpu(),
    )
