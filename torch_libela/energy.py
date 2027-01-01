"""The energy model, written as contact counts times energy parameters.

    E(pose) = epsilon * n_hydrophobic + alpha * epsilon * n_opposite + like_charge * n_like
              + omega * epsilon * n_charge_water - eta * epsilon * n_hydrophobic_water

The counts are integers that depend only on geometry. The parameters enter
linearly afterwards, so one scan of the lattice serves every (epsilon, alpha, T).
"""

from __future__ import annotations

from dataclasses import dataclass

import torch

from .lattice import EMPTY, NEGATIVE, POSITIVE, WALL, WATER
from .ligand import HYDROPHOBIC, MINUS, PLUS

N_TERMS = 5  # hydrophobic, opposite charges, like charges, charge-water, hydrophobic-water
CHARGE_WATER, GREASE_WATER = 3, 4


@dataclass(frozen=True)
class EnergyModel:
    """Energies in kcal/mol; negative is attractive.

    `sites` sets how the receptor states are read:
      "contact"  states 1, 2 and -2 are receptor atoms and block the ligand, which sits
                 on empty cells (0) and gains energy from the cells around it. This is
                 the C++ draft's model.
      "overlap"  only state 1 blocks. The ligand sits on 0 (empty, hydrophobic), 2 and -2
                 (empty, charged) and gains energy from the cells it covers.

    `neighbours` is "von_neumann" (4 cells, default) or "moore" (8 cells, diagonals weigh the
    same; the C++ draft's choice). It applies to "contact" only.
    `like_charge` is the energy of a like-charge pair, in kcal/mol; positive repels.

    Solvent, state 3. Two contacts with a water cell, as fractions of epsilon:
      `omega`  a charged site gains omega * |epsilon|;
      `eta`    a hydrophobic site pays eta * |epsilon|.
    Water does not block the ligand; a cell that the ligand covers holds no water. With
    "contact", the space beyond the edge of the lattice counts as water. State 0 is a dry cell:
    nothing there attracts or repels. With omega = eta = 0, states 3 and 0 are the same thing.
    `receptor_water` (default) applies both contacts to the receptor's own atoms (1, 2 and -2):
    covering water next to a charge costs omega * |epsilon|, next to a hydrophobic atom it gains
    eta * |epsilon|. It has no effect with "overlap".

    `EnergyModel.draft()` is the C++ draft's model and the default of versions 0.1 and 0.2.
    """

    epsilon: float = -0.5
    alpha: float = 3.0
    like_charge: float = 1.5
    sites: str = "contact"
    neighbours: str = "von_neumann"
    omega: float = 0.1
    eta: float = 0.5
    receptor_water: bool = True

    def __post_init__(self):
        if self.sites not in ("contact", "overlap"):
            raise ValueError("sites must be 'contact' or 'overlap'")
        if self.neighbours not in ("moore", "von_neumann"):
            raise ValueError("neighbours must be 'moore' or 'von_neumann'")

    @classmethod
    def draft(cls, epsilon: float = -0.5, alpha: float = 3.0, **kwargs) -> EnergyModel:
        """8 neighbours, no like-charge energy, no solvent, unless `kwargs` says otherwise."""
        old = {"like_charge": 0.0, "neighbours": "moore", "omega": 0.0, "eta": 0.0}
        return cls(epsilon, alpha, **(old | kwargs))

    @property
    def has_solvent(self) -> bool:
        return self.omega != 0 or self.eta != 0

    @property
    def coefficients(self) -> torch.Tensor:
        """Energy per count, in the order of the terms."""
        return torch.tensor(
            [self.epsilon, self.alpha * self.epsilon, self.like_charge,
             self.omega * self.epsilon, -self.eta * self.epsilon],
            dtype=torch.float64,
        )

    @property
    def blocking(self) -> tuple[int, ...]:
        return (WALL, POSITIVE, NEGATIVE) if self.sites == "contact" else (WALL,)

    @property
    def kernel(self) -> torch.Tensor:
        """3 x 3 mask of the receptor cells that one ligand site feels."""
        if self.sites == "overlap":
            rows = [[0, 0, 0], [0, 1, 0], [0, 0, 0]]
        elif self.neighbours == "moore":
            rows = [[1, 1, 1], [1, 0, 1], [1, 1, 1]]
        else:
            rows = [[0, 1, 0], [1, 0, 1], [0, 1, 0]]
        return torch.tensor(rows)

    @property
    def pairs(self) -> tuple[tuple[int, int, int], ...]:
        """(term, ligand type, receptor state) of every pair that interacts."""
        greasy = WALL if self.sites == "contact" else EMPTY
        return (
            (0, HYDROPHOBIC, greasy),
            (1, PLUS, NEGATIVE),
            (1, MINUS, POSITIVE),
            (2, PLUS, POSITIVE),
            (2, MINUS, NEGATIVE),
            (CHARGE_WATER, PLUS, WATER),
            (CHARGE_WATER, MINUS, WATER),
            (GREASE_WATER, HYDROPHOBIC, WATER),
        )
