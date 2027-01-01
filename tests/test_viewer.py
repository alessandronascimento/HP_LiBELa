"""The viewer's JavaScript model must give the package's numbers."""

import json
import shutil
import subprocess
from pathlib import Path

import pytest
import torch

import torch_libela as tl

LATTICES = sorted((Path(__file__).parent.parent / "lattices").glob("*.lattice"))


@pytest.mark.skipif(shutil.which("node") is None, reason="needs node")
def test_viewer_matches_package(tmp_path):
    lattices = [tl.Lattice.from_file(p) for p in LATTICES]
    page = tl.write_viewer(tmp_path / "v.html", lattices).read_text()
    model_code = page.split("<script>")[1].split("</script>")[0]
    cases, expected = [], []
    for i, lattice in enumerate(lattices):
        for shapes in ("triangle", "chain"):
            for sites in ("contact", "overlap"):
                for ligand in ("H+-", "++H"):
                    cases.append({"i": i, "shapes": shapes, "sites": sites, "ligand": ligand,
                                      "eps": -0.4, "alp": 2.2, "like": 0.6, "near": "moore", "T": 250})
                    ms = tl.scan(lattice, tl.Ligand(ligand, shapes),
                                 tl.EnergyModel(-0.4, 2.2, 0.6, sites, "moore", omega=0, eta=0))
                    b = tl.binding_thermodynamics(ms, 250)
                    expected.append([ms.n_states, ms.reference_states, float(ms.energies.min()),
                                     float(b.dF), float(b.dU), float(b.minus_TdS)])
    rng = torch.Generator().manual_seed(4)
    states = torch.tensor([0, 0, 1, 2, -2, 3, 3, 3])
    for i in range(24):  # random receptors with water, some with the receptor-side term
        grid = states[torch.randint(len(states), (6, 7), generator=rng)]
        shapes, sites = ("triangle", "chain")[i % 2], ("contact", "overlap")[i // 2 % 2]
        near, eta = ("von_neumann", "moore")[i // 12], (0.5, 0.0, 0.8)[i % 3]
        both, ligand = sites == "contact" and i % 12 >= 4, ("H+-", "-HH", "+++")[i % 3]
        cases.append({"grid": grid.tolist(), "shapes": shapes, "sites": sites, "ligand": ligand,
                      "eps": -0.4, "alp": 2.2, "like": 0.6, "omega": 0.35, "eta": eta, "near": near,
                      "recw": both, "T": 250})
        ms = tl.scan(tl.Lattice(grid), tl.Ligand(ligand, shapes),
                     tl.EnergyModel(-0.4, 2.2, 0.6, sites, near, 0.35, eta, both))
        b = tl.binding_thermodynamics(ms, 250)
        expected.append([ms.n_states, ms.reference_states, float(ms.energies.min()),
                         float(b.dF), float(b.dU), float(b.minus_TdS)])
    code = model_code + f"""
    console.log(JSON.stringify({json.dumps(cases)}.map(c => {{
      const s = scan({{omega: 0, eta: 0, recw: false, grid: CFG.lattices[c.i ?? 0].grid, ...c}}), t = thermo(s, c.T);
      return [s.poses.length, s.ref, s.low, t.dF, t.dU, t.mTdS]; }})))"""
    out = json.loads(subprocess.run(["node", "-e", code], capture_output=True, text=True, check=True).stdout)
    for ours, theirs in zip(out, expected):
        assert ours == pytest.approx(theirs, abs=1e-9)


def test_notebook_viewer_and_text_round_trip():
    lattice = tl.Lattice.from_file(LATTICES[0])
    html = tl.NotebookViewer([lattice], height=700)._repr_html_()
    assert html.startswith("<iframe") and 'height="700"' in html and html.count("<") == 2
    text = "8 8\n" + "\n".join(" ".join(map(str, row)) for row in lattice.grid.tolist())
    assert (tl.Lattice.from_text(text).grid == lattice.grid).all()
