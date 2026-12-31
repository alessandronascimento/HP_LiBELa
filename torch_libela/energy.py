"""The energy model, written as contact counts times energy parameters.

    E(pose) = epsilon * n_hydrophobic + alpha * epsilon * n_opposite + like_charge * n_like
              + omega * epsilon * n_water

The counts are integers that depend only on geometry. The parameters enter
linearly afterwards, so one scan of the lattice serves every (epsilon, alpha, T).
"""

from __future__ import annotations

from dataclasses import dataclass

import torch

from .lattice import EMPTY, NEGATIVE, POSITIVE, WALL, WATER
from .ligand import HYDROPHOBIC, MINUS, PLUS

N_TERMS = 4  # hydrophobic, opposite charges, like charges, water


@dataclass(frozen=True)
class EnergyModel:
    """Energies in kcal/mol; negative is attractive.

    `sites` sets how the receptor states are read:
      "contact"  states 1, 2 and -2 are receptor atoms and block the ligand, which sits
                 on empty cells (0) and gains energy from the cells around it. This is
                 the C++ draft's model.
      "overlap"  only state 1 blocks. The ligand sits on 0 (empty, hydrophobic), 2 and -2
                 (empty, charged) and gains energy from the cells it covers.

    `neighbours` is "moore" (8 cells, diagonals weigh the same; the draft's choice) or
    "von_neumann" (4 cells). It applies to "contact" only.
    `like_charge` is the energy of a like-charge pair. The draft has none (0).

    Solvent. `omega` is the strength of a contact between a charged site and a water cell
    (state 3), as a fraction of epsilon. Water does not block the ligand; a cell that the
    ligand covers holds no water. Hydrophobic sites do not feel water. With "contact", the space
    beyond the edge of the lattice counts as water. omega = 0 (default) is the model without
    solvent, in which 3 and 0 are the same thing.
    `receptor_water` (default) applies the same contact to the receptor's own charges: the ligand
    pays omega * |epsilon| for each water contact that it takes from them. It has no effect
    with "overlap", where the ligand sits on the charged cells.
    """

    epsilon: float = -0.5
    alpha: float = 3.0
    like_charge: float = 0.0
    sites: str = "contact"
    neighbours: str = "moore"
    omega: float = 0.0
    receptor_water: bool = True

    def __post_init__(self):
        if self.sites not in ("contact", "overlap"):
            raise ValueError("sites must be 'contact' or 'overlap'")
        if self.neighbours not in ("moore", "von_neumann"):
            raise ValueError("neighbours must be 'moore' or 'von_neumann'")

    @property
    def coefficients(self) -> torch.Tensor:
        """Energy per count, in the order of the terms."""
        return torch.tensor(
            [self.epsilon, self.alpha * self.epsilon, self.like_charge, self.omega * self.epsilon],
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
            (3, PLUS, WATER),
            (3, MINUS, WATER),
        )
