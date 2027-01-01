"""Exhaustive scan of every rotational and translational state, by convolution.

Two convolutions replace the loop over poses:
  1. receptor states * neighbourhood kernel -> how many contacts of each kind a
     ligand site of each type would make in each cell;
  2. those fields * one kernel per ligand state -> contact counts of the whole ligand,
     for every state and position at once. The same kernels, applied to the blocked
     cells, count clashes. Cells beyond the edge count as blocked.

A ligand site must not count water in a cell that another ligand site covers. That
correction is linear in the water cells too, so it is two more channels of step 2, one for
charged and one for hydrophobic neighbours.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from functools import cached_property

import torch
import torch.nn.functional as F

from .energy import CHARGE_WATER, GREASE_WATER, N_TERMS, EnergyModel
from .lattice import EMPTY, NEGATIVE, POSITIVE, WALL, WATER, Lattice
from .ligand import HYDROPHOBIC, Ligand

N_TYPES = 3
COVERED = {CHARGE_WATER: 3, GREASE_WATER: 4}  # extra channels: water in the cell itself
N_CHANNELS = 5


def site_fields(grids: torch.Tensor, model: EnergyModel) -> tuple[torch.Tensor, torch.Tensor]:
    """For `grids` (B, H, W): counts (B, terms, channels, H, W) made by one ligand site
    in each cell, and the blocked cells (B, H, W), both float32 (exact for counts).
    The last two channels mark the water cells; `covered_water` says how often to subtract them."""
    b, h, w = grids.shape
    kernel = model.kernel.to(grids.device, torch.float32)[None, None]
    fields = torch.zeros(b, N_TERMS, N_CHANNELS, h, w, device=grids.device)

    def neighbours(cells, outside=0.0):
        return F.conv2d(F.pad(cells.float()[:, None], (1,) * 4, value=outside), kernel)[:, 0]

    for term, ligand_type, state in model.pairs:
        fields[:, term, ligand_type] = neighbours(grids == state, float(state == WATER))
    water = (grids == WATER).float()
    for term, channel in COVERED.items():
        fields[:, term, channel] = water
    if model.receptor_water and model.sites == "contact":  # receptor atoms lose the water here
        charges = (grids == POSITIVE) | (grids == NEGATIVE)
        for term, atoms in ((CHARGE_WATER, charges), (GREASE_WATER, grids == WALL)):
            fields[:, term, :N_TYPES] -= (water * neighbours(atoms))[:, None]
    blocked = torch.zeros(b, h, w, device=grids.device)
    for state in model.blocking:
        blocked += grids == state
    return fields, blocked


def covered_water(ligand: Ligand, model: EnergyModel) -> torch.Tensor:
    """(2, states, sites): how many charged, and how many hydrophobic, ligand sites have each
    site as a neighbour. If that site stands on a water cell, this many contacts were counted
    that do not exist."""
    offsets = ligand.offsets
    gap = offsets[:, :, None] - offsets[:, None]  # (states, sites, sites, 2)
    near = (gap.abs() <= 1).all(-1)
    felt = model.kernel[gap[..., 0].clamp(-1, 1) + 1, gap[..., 1].clamp(-1, 1) + 1]
    apart = ~torch.eye(offsets.shape[1], dtype=torch.bool)
    charged = torch.tensor([t != HYDROPHOBIC for t in ligand.types])
    touch = near & apart & (felt > 0)
    return torch.stack([(touch & kind).sum(-1) for kind in (charged, ~charged)])


def pose_counts(
    grids: torch.Tensor, ligand: Ligand, model: EnergyModel
) -> tuple[torch.Tensor, torch.Tensor]:
    """For a batch of receptors (B, H, W): contact counts (B, terms, states, H, W) and
    the mask (B, states, H, W) of allowed placements. H and W index the first site."""
    fields, blocked = site_fields(grids, model)
    b, _, _, h, w = fields.shape
    offsets = ligand.offsets
    reach = int(offsets.abs().max())
    n_states, _, _ = offsets.shape

    covered = covered_water(ligand, model).to(grids.device, torch.float32)
    kernels = torch.zeros(n_states, N_CHANNELS, 2 * reach + 1, 2 * reach + 1, device=grids.device)
    for site, ligand_type in enumerate(ligand.types):
        rows, cols = (offsets[:, site] + reach).unbind(-1)
        kernels[torch.arange(n_states), ligand_type, rows, cols] = 1
        for channel, count in zip(COVERED.values(), covered):
            kernels[torch.arange(n_states), channel, rows, cols] = -count[:, site]

    pad = (reach,) * 4
    counts = F.conv2d(F.pad(fields.reshape(b * N_TERMS, N_CHANNELS, h, w), pad), kernels)
    footprint = kernels[:, :N_TYPES].sum(1, keepdim=True)
    clashes = F.conv2d(F.pad(blocked[:, None], pad, value=1.0), footprint)
    return counts.reshape(b, N_TERMS, n_states, h, w).round().to(torch.int32), clashes < 0.5


@dataclass(frozen=True)
class Microstates:
    """Every allowed placement of one ligand on one receptor."""

    lattice: Lattice
    ligand: Ligand
    model: EnergyModel
    counts: torch.Tensor  # (terms, states, H, W)
    valid: torch.Tensor  # (states, H, W)

    @property
    def n_states(self) -> int:
        return int(self.valid.sum())

    @cached_property
    def index(self) -> torch.Tensor:
        """(n, 3): ligand state, row and column of the first site, per microstate."""
        return self.valid.nonzero()

    @cached_property
    def contacts(self) -> torch.Tensor:
        """(n, terms) integer contact counts per microstate."""
        return self.counts[:, self.valid].T

    @cached_property
    def energies(self) -> torch.Tensor:
        """(n,) energies in kcal/mol, float64."""
        return self.contacts.double() @ self.model.coefficients

    @cached_property
    def cells(self) -> torch.Tensor:
        """(n, sites, 2) row and column of every ligand site."""
        return self.ligand.offsets[self.index[:, 0]] + self.index[:, None, 1:]

    @cached_property
    def reference_levels(self) -> tuple[torch.Tensor, torch.Tensor]:
        """Energies and numbers of placements of the unbound ligand, on an open sheet of
        the same size with water everywhere. Without solvent all are at 0."""
        r = self.ligand.offsets
        spans = r.amax(1) - r.amin(1)
        room = (torch.tensor(self.lattice.shape) - spans).clamp(min=0).prod(-1)
        charged = sum(t != HYDROPHOBIC for t in self.ligand.types)
        sites = torch.tensor([charged, len(self.ligand.types) - charged])
        water = sites * self.model.kernel.sum() - covered_water(self.ligand, self.model).sum(-1).T
        energy = water.double() @ self.model.coefficients[[CHARGE_WATER, GREASE_WATER]]
        levels, which = torch.unique((energy * 1e9).round(), return_inverse=True)
        g = torch.zeros(len(levels), dtype=torch.int64).index_add_(0, which, room)
        return levels[g > 0] / 1e9, g[g > 0]

    @cached_property
    def reference_states(self) -> int:
        """Number of placements on the open sheet."""
        return int(self.reference_levels[1].sum())

    def ground_states(self) -> torch.Tensor:
        """Indices of all microstates that share the lowest energy."""
        self._require_states()
        return (self.energies < self.energies.min() + 1e-9).nonzero()[:, 0]

    def probabilities(self, temperature: float, gas_constant: float | None = None) -> torch.Tensor:
        """Boltzmann probability of every microstate."""
        from .thermo import R_CODATA

        return torch.softmax(-self.energies / ((gas_constant or R_CODATA) * temperature), 0)

    def occupancy(self, temperature: float) -> torch.Tensor:
        """(sites, H, W): probability that each ligand site is in each cell."""
        p = self.probabilities(temperature)
        h, w = self.lattice.shape
        out = torch.zeros(len(self.ligand.types), h * w, dtype=torch.float64)
        for site in range(len(out)):
            out[site].index_add_(0, self.cells[:, site, 0] * w + self.cells[:, site, 1], p)
        return out.reshape(-1, h, w)

    def best_energy_map(self) -> torch.Tensor:
        """(H, W): lowest energy of any placement that covers each cell (inf if none)."""
        h, w = self.lattice.shape
        out = torch.full((h * w,), torch.inf, dtype=torch.float64)
        flat = (self.cells[..., 0] * w + self.cells[..., 1]).flatten()
        each = self.energies.repeat_interleave(self.cells.shape[1])
        return out.scatter_reduce_(0, flat, each, "amin").reshape(h, w)

    def cost_vector(self, blocked_energy: float) -> torch.Tensor:
        """Energies on a register: entry `state * H * W + row * W + col`, padded to a power
        of two. Placements that clash, and the padding, get `blocked_energy`.

        This is the diagonal of the cost Hamiltonian for a quantum search."""
        full = torch.full(self.valid.shape, float(blocked_energy), dtype=torch.float64)
        full[self.valid] = self.energies
        size = 2 ** (full.numel() - 1).bit_length()
        return F.pad(full.flatten(), (0, size - full.numel()), value=float(blocked_energy))

    def _require_states(self):
        if self.n_states == 0:
            raise ValueError(f"the ligand does not fit anywhere on lattice '{self.lattice.name}'")


def scan(
    lattice: Lattice,
    ligand: Ligand | None = None,
    model: EnergyModel | None = None,
    device: str | torch.device = "cpu",
) -> Microstates:
    """Evaluate every placement of `ligand` on `lattice`. The convolutions run on
    `device`; the results come back to the CPU, where float64 is always available."""
    ligand, model = ligand or Ligand(), model or EnergyModel()
    if model.has_solvent and not lattice.has_water and bool((lattice.grid == EMPTY).any()):
        warnings.warn(
            f"lattice '{lattice.name}' has no water cells (3), so all its empty cells (0) are dry and "
            "nothing on it faces solvent. Use lattice.solvated() to fill them with water.",
            stacklevel=2,
        )
    counts, valid = pose_counts(lattice.grid[None].to(device), ligand, model)
    return Microstates(lattice, ligand, model, counts[0].cpu(), valid[0].cpu())
