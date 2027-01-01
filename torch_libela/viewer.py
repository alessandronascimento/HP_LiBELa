"""The interactive viewer: one HTML page that needs no server and no Python."""

from __future__ import annotations

import json
from html import escape
from pathlib import Path

from .energy import EnergyModel
from .lattice import Lattice
from .ligand import Ligand
from .thermo import R_CODATA


def viewer_page(
    lattices: list[Lattice],
    ligand: Ligand | None = None,
    model: EnergyModel | None = None,
    temperature: float = 300.0,
) -> str:
    """The HTML of the page. It recomputes the full scan as the user edits lattice, ligand,
    energies or temperature, and anneals live. `tests/test_viewer.py` checks its numbers against
    this package. Ligands have three sites."""
    ligand, model = ligand or Ligand(), model or EnergyModel()
    config = {
        "R": R_CODATA,
        "lattices": [{"name": lat.name, "grid": lat.grid.tolist()} for lat in lattices],
        "offsets": {s: Ligand("HHH", s).offsets.tolist() for s in ("triangle", "chain")},
        "ligand": ligand.label,
        "shapes": ligand.shapes,
        "epsilon": model.epsilon,
        "alpha": model.alpha,
        "like": model.like_charge,
        "sites": model.sites,
        "omega": model.omega,
        "eta": model.eta,
        "near": model.neighbours,
        "receptorWater": model.receptor_water,
        "kernels": {
            "von_neumann": EnergyModel(neighbours="von_neumann").kernel.tolist(),
            "moore": EnergyModel(neighbours="moore").kernel.tolist(),
            "overlap": EnergyModel(sites="overlap").kernel.tolist(),
        },
        "T": temperature,
    }
    if len(ligand.types) != 3:
        raise ValueError("the viewer shows ligands of three sites")
    text = (Path(__file__).parent / "viewer.html").read_text(encoding="utf-8")
    data = json.dumps(config).replace("<", "\\u003c")
    return text.replace("/*CONFIG*/null", data)


def write_viewer(path: str | Path, lattices: list[Lattice], *args, **kwargs) -> Path:
    """Save the page as a file. Takes the arguments of `viewer_page`."""
    path = Path(path)
    path.write_text(viewer_page(lattices, *args, **kwargs), encoding="utf-8")
    return path


class NotebookViewer:
    """The page inside a Jupyter or Colab cell. Make it the last line of the cell."""

    def __init__(self, lattices: list[Lattice], *args, height: int = 1300, **kwargs):
        self.page, self.height = viewer_page(lattices, *args, **kwargs), height

    def _repr_html_(self) -> str:
        return (
            f'<iframe srcdoc="{escape(self.page)}" width="100%" height="{self.height}" '
            'style="border:0" title="Lattice binding explorer"></iframe>'
        )
