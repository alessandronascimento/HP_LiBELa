"""The receptor: a 2D grid of site states, read from a text file."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import torch

EMPTY, WALL, POSITIVE, NEGATIVE = 0, 1, 2, -2
STATES = (EMPTY, WALL, POSITIVE, NEGATIVE)


@dataclass(frozen=True)
class Lattice:
    """`grid[row, col]` holds one of 0, 1, 2, -2. What each state means for the
    ligand (which sites block it, which attract it) is set by `EnergyModel`."""

    grid: torch.Tensor
    name: str = "lattice"

    def __post_init__(self):
        grid = torch.as_tensor(self.grid, dtype=torch.int64).cpu()
        if grid.ndim != 2 or grid.numel() == 0:
            raise ValueError(f"a lattice is a non-empty 2D grid, got shape {tuple(grid.shape)}")
        unknown = set(grid.unique().tolist()) - set(STATES)
        if unknown:
            raise ValueError(f"unknown site states {sorted(unknown)}; allowed: {STATES}")
        object.__setattr__(self, "grid", grid)

    @property
    def shape(self) -> tuple[int, int]:
        return tuple(self.grid.shape)

    @classmethod
    def from_file(cls, path: str | Path) -> Lattice:
        """Read a text file: see `from_text`."""
        path = Path(path)
        try:
            return cls.from_text(path.read_text(), name=path.stem)
        except ValueError as error:
            raise ValueError(f"{path}: {error}") from None

    @classmethod
    def from_text(cls, text: str, name: str = "lattice") -> Lattice:
        """Read `rows cols` followed by the site states. `#` starts a comment."""
        text = "\n".join(line.split("#")[0] for line in text.splitlines())
        try:
            rows, cols, *sites = (int(token) for token in text.split())
        except ValueError as error:
            raise ValueError(f"expected 'rows cols' and then integers ({error})") from None
        if rows < 1 or cols < 1 or len(sites) != rows * cols:
            raise ValueError(f"header says {rows} x {cols}, but {len(sites)} sites follow")
        return cls(torch.tensor(sites).reshape(rows, cols), name=name)

    @classmethod
    def empty(cls, rows: int, cols: int) -> Lattice:
        return cls(torch.zeros(rows, cols, dtype=torch.int64), name="empty")

    def to_file(self, path: str | Path) -> None:
        rows = [" ".join(f"{v:2d}" for v in row) for row in self.grid.tolist()]
        Path(path).write_text("\n".join([f"{self.shape[0]} {self.shape[1]}", *rows]) + "\n")

    def __str__(self) -> str:
        symbol = {EMPTY: ".", WALL: "#", POSITIVE: "+", NEGATIVE: "-"}
        return "\n".join(" ".join(symbol[v] for v in row) for row in self.grid.tolist())
