"""The scan and the thermodynamics against (a) the C++ draft, compiled and run,
and (b) a plain-loop enumeration that shares no code with the package."""

import json
import math
from itertools import permutations, product
from pathlib import Path

import pytest
import torch

import torch_libela as tl

ROOT = Path(__file__).parent.parent
CPP = json.loads((Path(__file__).parent / "data/cpp_draft.json").read_text())
NAMES = sorted(CPP)
DRAFT = tl.EnergyModel.draft()


def load(name):
    return tl.Lattice.from_file(ROOT / f"lattices/{name}.lattice")


def brute_force(grid, sites, shapes="triangle", mode="contact", near="moore",
                eps=-0.5, alpha=3.0, like=0.0):
    """{(cell, cell, cell): energy} by loops over all triples of cells."""
    h, w = len(grid), len(grid[0])
    sign = {"H": 0, "+": 1, "-": -1}
    free = [(r, c) for r, c in product(range(h), range(w))
            if grid[r][c] == 0 or (mode == "overlap" and grid[r][c] != 1)]
    out = {}
    for triple in permutations(free, 3):
        rows, cols = zip(*triple)
        if shapes == "triangle":
            ok = max(rows) - min(rows) == 1 and max(cols) - min(cols) == 1
        else:
            ok = all(math.dist(triple[i], triple[i + 1]) == 1 for i in (0, 1))
        if not ok:
            continue
        e = 0.0
        for (r, c), s in zip(triple, sites):
            for y, x in product(range(h), range(w)):
                gap = (abs(y - r), abs(x - c))
                if mode == "overlap":
                    feels = gap == (0, 0)
                else:
                    feels = max(gap) == 1 if near == "moore" else sum(gap) == 1
                state = grid[y][x]
                if not feels or (mode == "contact" and state == 0):
                    continue
                if sign[s] == 0:
                    e += eps if state == (0 if mode == "overlap" else 1) else 0
                elif abs(state) == 2:
                    e += like if sign[s] * state > 0 else alpha * eps
        out[triple] = e
    return out


def as_dict(ms):
    cells = [tuple(map(tuple, pose)) for pose in ms.cells.tolist()]
    assert len(set(cells)) == len(cells)  # no microstate twice
    return dict(zip(cells, ms.energies.tolist()))


@pytest.mark.parametrize("name", NAMES)
def test_every_pose_matches_cpp(name):
    cpp = {((a, b), (c, d), (e, f)): x for a, b, c, d, e, f, x in CPP[name]["poses"]}
    ours = as_dict(tl.scan(load(name), model=DRAFT))
    assert ours.keys() == cpp.keys()
    assert all(abs(ours[k] - cpp[k]) < 1e-9 for k in cpp)


@pytest.mark.parametrize("name", NAMES)
def test_thermodynamics_match_cpp(name):
    for ref in CPP[name]["thermo"]:
        ms = tl.scan(load(name), model=tl.EnergyModel.draft(ref["epsilon"], ref["alpha"]))
        t = tl.thermodynamics(ms.energies, ref["T"], gas_constant=tl.R_DRAFT)
        assert ms.n_states == ref["n"]
        for ours, key in ((ms.energies.min(), "lowest"), (t.F, "F"), (t.U, "U"), (t.S, "S")):
            assert float(ours) == pytest.approx(ref[key], abs=1e-10)


CASES = [
    {"shapes": s, "mode": m, "near": n}
    for s, m, n in [("triangle", "contact", "moore"), ("triangle", "overlap", "moore"),
                    ("chain", "contact", "moore"), ("chain", "contact", "von_neumann"),
                    ("chain", "overlap", "moore")]
]


@pytest.mark.parametrize("case", CASES, ids=lambda c: "-".join(c.values()))
def test_brute_force_random_lattices(case):
    rng = torch.Generator().manual_seed(1)
    states = torch.tensor([0, 0, 0, 1, 1, 2, -2])
    for sites in ("H+-", "H++", "-HH"):
        grid = states[torch.randint(len(states), (4, 6), generator=rng)]
        ms = tl.scan(
            tl.Lattice(grid), tl.Ligand(sites, case["shapes"]),
            tl.EnergyModel(-0.4, 2.5, 0.7, case["mode"], case["near"], omega=0, eta=0),
        )
        expected = brute_force(grid.tolist(), sites, eps=-0.4, alpha=2.5, like=0.7, **case)
        ours = as_dict(ms)
        assert ours.keys() == expected.keys()
        assert all(abs(ours[k] - expected[k]) < 1e-9 for k in expected)


def test_reference_sheet():
    for shapes in ("triangle", "chain"):
        ms = tl.scan(tl.Lattice.empty(5, 7), tl.Ligand("H+-", shapes), DRAFT)
        assert ms.reference_states == ms.n_states
        b = tl.binding_thermodynamics(ms, [100, 300])
        for value in (b.dF, b.dU, b.dS):
            assert value.abs().max() < 1e-12
    assert tl.scan(tl.Lattice.bulk_water(8, 8)).n_states == 1176  # 49 blocks x 4 triangles x 6


def test_thermodynamic_identities():
    ms = tl.scan(load("default"), model=DRAFT)
    T = torch.linspace(50, 2000, 40, dtype=torch.float64, requires_grad=True)
    t = tl.thermodynamics(ms.energies, T)
    (dlnQ,) = torch.autograd.grad(t.lnQ.sum(), T, retain_graph=True)
    (dF,) = torch.autograd.grad(t.F.sum(), T, retain_graph=True)
    (dU,) = torch.autograd.grad(t.U.sum(), T)
    assert torch.allclose(tl.R_CODATA * T**2 * dlnQ, t.U, atol=1e-10)
    assert torch.allclose(-dF, t.S, atol=1e-10)
    assert torch.allclose(dU, t.Cv, atol=1e-10)


def test_limits():
    ms = tl.scan(load("two_sites"), model=DRAFT)
    _, g = tl.density_of_states(ms)
    cold = tl.thermodynamics(ms.energies, 1.0)
    hot = tl.thermodynamics(ms.energies, 1e9)
    assert float(cold.U) == pytest.approx(float(ms.energies.min()))
    assert float(cold.S) == pytest.approx(tl.R_CODATA * math.log(g[0]))  # degeneracy
    assert float(hot.S) == pytest.approx(tl.R_CODATA * math.log(ms.n_states))
    assert g.sum() == ms.n_states and g[0] == len(ms.ground_states())


def test_parameter_scan_equals_separate_scans():
    lattice = load("big_pocket")
    grid = tl.parameter_scan(tl.scan(lattice, model=DRAFT), [200, 600], [-0.3, -0.5], [-1, 0, 3])
    assert grid.F.shape == (2, 3, 2)
    for i, eps in enumerate((-0.3, -0.5)):
        for j, alpha in enumerate((-1, 0, 3)):
            ms = tl.scan(lattice, model=tl.EnergyModel.draft(eps, alpha))
            one = tl.thermodynamics(ms.energies, [200, 600])
            for key in ("F", "U", "S", "Cv"):
                assert torch.allclose(getattr(grid, key)[i, j], getattr(one, key), atol=1e-12)


def test_batch_equals_single():
    grids = torch.stack([load(n).grid for n in NAMES])
    counts, valid = tl.pose_counts(grids, tl.Ligand(), DRAFT)
    for i, name in enumerate(NAMES):
        ms = tl.scan(load(name), model=DRAFT)
        assert torch.equal(valid[i], ms.valid)
        assert torch.equal(counts[i][:, valid[i]], ms.counts[:, ms.valid])


def test_maps_and_cost_vector():
    ms = tl.scan(load("default"), model=DRAFT)
    occ = ms.occupancy(300)
    assert torch.allclose(occ.sum((1, 2)), torch.ones(3, dtype=torch.float64))
    assert occ[:, load("default").grid != 0].abs().max() == 0
    assert ms.best_energy_map().min() == ms.energies.min()
    cost = ms.cost_vector(10.0)
    s, r, c = ms.index[ms.ground_states()[0]].tolist()
    assert len(cost) == 2048 and int(cost.argmin()) == s * 64 + r * 8 + c
    assert int((cost < 10).sum()) == ms.n_states


def test_bad_input(tmp_path):
    (tmp_path / "short.lattice").write_text("2 2\n0 1 0\n")
    (tmp_path / "state.lattice").write_text("1 2\n0 5\n")
    (tmp_path / "ok.lattice").write_text("# note\n1 2  # size\n0 -2\n")
    for bad in ("short", "state"):
        with pytest.raises(ValueError):
            tl.Lattice.from_file(tmp_path / f"{bad}.lattice")
    lattice = tl.Lattice.from_file(tmp_path / "ok.lattice")
    lattice.to_file(tmp_path / "copy.lattice")
    assert torch.equal(tl.Lattice.from_file(tmp_path / "copy.lattice").grid, lattice.grid)
    full = tl.scan(tl.Lattice(torch.ones(4, 4)))
    for call in (full.ground_states, lambda: tl.binding_thermodynamics(full, 300)):
        with pytest.raises(ValueError, match="fit"):
            call()
    with pytest.raises(ValueError):
        tl.Ligand("H+?")
