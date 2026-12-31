"""The ligand: a few typed sites and the set of shapes they can take."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from itertools import product

import torch

HYDROPHOBIC, PLUS, MINUS = 0, 1, 2  # channel numbers used by the convolutions
_CODES = {"H": HYDROPHOBIC, "+": PLUS, "-": MINUS, 0: HYDROPHOBIC, 1: HYDROPHOBIC, 2: PLUS, -2: MINUS}


@dataclass(frozen=True)
class Ligand:
    """`sites` is a string such as "H+-", or a list of codes: 0 or 1 is hydrophobic,
    2 positive, -2 negative.

    `shapes` sets the internal and rotational states:
      "triangle"  the three sites fill three cells of a 2 x 2 block, in any order
                  (24 states per position). This is the C++ draft's ligand.
      "chain"     a self-avoiding chain with unit bonds, bent or straight
                  (12 states per position for three sites; any length works).
    """

    sites: str | tuple[int, ...] = "H+-"
    shapes: str = "triangle"

    def __post_init__(self):
        if not isinstance(self.sites, str):
            object.__setattr__(self, "sites", tuple(self.sites))
        unknown = [s for s in self.sites if s not in _CODES]
        if unknown or not self.sites:
            raise ValueError(f"unknown ligand sites {unknown}; use H, + and -, or 0/1, 2 and -2")
        if self.shapes not in ("triangle", "chain"):
            raise ValueError("shapes must be 'triangle' or 'chain'")
        if self.shapes == "triangle" and len(self.sites) != 3:
            raise ValueError("the triangle shape set needs exactly three sites")

    @property
    def types(self) -> tuple[int, ...]:
        return tuple(_CODES[s] for s in self.sites)

    @property
    def label(self) -> str:
        return "".join("H+-"[t] for t in self.types)

    @cached_property
    def offsets(self) -> torch.Tensor:
        """(states, sites, 2): row and column of each site relative to the first one.

        Two states never describe the same labelled placement, so no microstate is
        counted twice."""
        if self.shapes == "triangle":
            steps = list(product((-1, 0, 1), repeat=2))
            found = [
                ((0, 0), b, c)
                for b in steps
                for c in steps
                if len({(0, 0), b, c}) == 3
                and max(b[0], c[0], 0) - min(b[0], c[0], 0) == 1
                and max(b[1], c[1], 0) - min(b[1], c[1], 0) == 1
            ]
        else:
            found = [((0, 0),)]
            for _ in self.sites[1:]:
                found = [
                    (*walk, nxt)
                    for walk in found
                    for d in ((-1, 0), (0, 1), (1, 0), (0, -1))
                    if (nxt := (walk[-1][0] + d[0], walk[-1][1] + d[1])) not in walk
                ]
        return torch.tensor(found, dtype=torch.int64)
