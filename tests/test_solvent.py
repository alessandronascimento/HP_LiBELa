"""The solvent model (state 3) against plain loops, exact identities and limits."""

import math
from dataclasses import replace
from itertools import permutations, product
from pathlib import Path

import pytest
import torch

import torch_libela as tl

LATTICES = Path(__file__).parent.parent / "lattices"
DRY = ["default", "two_sites", "big_pocket", "tight_buried_pocket", "hydrophobic_pocket"]
STATES = torch.tensor([0, 0, 0, 1, 2, -2, 3, 3, 3, 3])


def load(name):
    return tl.Lattice.from_file(LATTICES / f"{name}.lattice")


def total_energy(grid, pose, sites, m):
    """Energy of ligand + receptor + water by listing every pair of cells. Nothing is subtracted
    for hidden contacts: the ligand is written over the water, then all contacts are counted."""
    h, w = len(grid), len(grid[0])
    inside = dict(zip(pose, sites))

    def at(r, c):
        return grid[r][c] if 0 <= r < h and 0 <= c < w else 3

    e = 0.0
    for (r, c), s in inside.items():
        if m.sites == "overlap":
            q = at(r, c)
            around = [q]
        else:
            around = [at(r + i, c + j) for i, j in product((-1, 0, 1), repeat=2)
                      if (i, j) != (0, 0) and (r + i, c + j) not in inside
                      and (m.neighbours == "moore" or abs(i) + abs(j) == 1)]
        for q in around:
            sign = {"H": 0, "+": 2, "-": -2}[s]
            if sign == 0:
                e += m.epsilon * (q == (1 if m.sites == "contact" else 0))
                e -= m.eta * m.epsilon * (q == 3)
            elif q == 3:
                e += m.omega * m.epsilon
            elif q == -sign:
                e += m.alpha * m.epsilon
            elif q == sign:
                e += m.like_charge
    if m.receptor_water and m.sites == "contact":  # water taken from receptor atoms, against the empty receptor
        for r, c in product(range(h), range(w)):
            if grid[r][c] in (1, 2, -2):
                for i, j in product((-1, 0, 1), repeat=2):
                    cell = (r + i, c + j)
                    if (i, j) != (0, 0) and cell in inside and at(*cell) == 3 \
                            and (m.neighbours == "moore" or abs(i) + abs(j) == 1):
                        e -= (-m.eta if grid[r][c] == 1 else m.omega) * m.epsilon
    return e


CASES = list(product(("triangle", "chain"), (("contact", "moore", False), ("contact", "moore", True),
                     ("contact", "von_neumann", True), ("overlap", "moore", False))))


@pytest.mark.parametrize("shapes,kind", CASES)
def test_every_pose_against_loops(shapes, kind):
    sites, near, both = kind
    rng = torch.Generator().manual_seed(7)
    m = tl.EnergyModel(-0.4, 2.5, 0.7, sites, near, 0.3, 0.45, both)
    for ligand in ("H+-", "+-+", "HH-"):
        grid = STATES[torch.randint(len(STATES), (5, 6), generator=rng)]
        ms = tl.scan(tl.Lattice(grid), tl.Ligand(ligand, shapes), m)
        cells = [tuple(map(tuple, p)) for p in ms.cells.tolist()]
        rows = grid.tolist()
        free = [(r, c) for r, c in product(range(5), range(6))
                if rows[r][c] in ((0, 3) if sites == "contact" else (0, 3, 2, -2))]
        allowed = 0
        for t in permutations(free, 3):
            y, x = zip(*t)
            allowed += (max(y) - min(y) == 1 == max(x) - min(x)) if shapes == "triangle" else all(
                math.dist(t[i], t[i + 1]) == 1 for i in (0, 1))
        assert len(set(cells)) == len(cells) == allowed > 0
        for pose, e in zip(cells, ms.energies.tolist()):
            assert e == pytest.approx(total_energy(rows, pose, ligand, m), abs=1e-6)


@pytest.mark.parametrize("name", DRY)
def test_no_solvent_is_the_old_model(name):
    """omega = eta = 0: water cells and empty cells are the same thing, bit for bit."""
    old, wet = (tl.scan(lat, model=tl.EnergyModel.draft()) for lat in (load(name), load(name).solvated()))
    assert torch.equal(old.index, wet.index) and torch.equal(old.energies, wet.energies)
    a, b = (tl.binding_thermodynamics(s, [100, 300]) for s in (old, wet))
    assert torch.equal(a.dF, b.dF) and torch.equal(a.dU, a.U) and torch.equal(b.dU, a.dU)


@pytest.mark.parametrize("shapes", ["triangle", "chain"])
@pytest.mark.parametrize("near", ["moore", "von_neumann"])
@pytest.mark.parametrize("sites", ["contact", "overlap"])
def test_bulk_water_binds_nothing(shapes, near, sites):
    m = tl.EnergyModel(sites=sites, neighbours=near, omega=0.4, eta=0.7)
    ms = tl.scan(tl.Lattice.bulk_water(6, 7), tl.Ligand("H+-", shapes), m)
    b = tl.binding_thermodynamics(ms, [100, 300, 900])
    for value in (b.dF, b.dU, b.dS):
        assert value.abs().max() < 1e-7
    if shapes == "triangle" and sites == "contact" and near == "moore":  # each site: 8 - 2 water cells
        assert torch.allclose(b.U_ref, torch.full((3,), (12 * 0.4 - 6 * 0.7) * -0.5, dtype=torch.float64))
    if shapes == "triangle" and sites == "contact" and near == "von_neumann":  # corner 2, ends 3
        e = sorted([(5 * 0.4 - 3 * 0.7) * -0.5] * 2 + [(6 * 0.4 - 2 * 0.7) * -0.5])
        assert ms.reference_levels[0].tolist() == pytest.approx(sorted(set(e)))


@pytest.mark.parametrize("name", DRY)
def test_hydrophobic_ligand_does_not_feel_omega(name):
    """Unless it takes water from the receptor's charges, which is switched off here."""
    lig = tl.Ligand("HHH")
    old = tl.binding_thermodynamics(tl.scan(load(name), lig, tl.EnergyModel.draft()), 300)
    new = tl.binding_thermodynamics(
        tl.scan(load(name).solvated(), lig, tl.EnergyModel.draft(omega=0.5, receptor_water=False)), 300)
    assert torch.equal(old.dF, new.dF) and torch.equal(old.dU, new.dU)


@pytest.mark.parametrize("near", ["moore", "von_neumann"])
@pytest.mark.parametrize("both", [False, True])
@pytest.mark.parametrize("name", DRY)
def test_fully_wet_receptor_is_an_exchange_energy(name, both, near):
    """With no dry cell, binding is the solvent-free model with shifted pair energies: every
    contact removes one water contact of the ligand site, and one of the receptor atom if
    `receptor_water` is on. A charge loses w, a hydrophobic atom gains h."""
    m = tl.EnergyModel(-0.5, 3.0, 0.7, "contact", near, 0.3, 0.45, both)
    w, h = -m.omega * m.epsilon, -m.eta * m.epsilon
    ms = tl.scan(load(name).solvated(), model=m)
    grid = load(name).grid.tolist()
    free = tl.scan(tl.Lattice.bulk_water(8, 8), model=m)  # the same ligand state in bulk water
    unbound = dict(zip(free.index[:, 0].tolist(), free.energies.tolist()))
    steps = [d for d in product((-1, 0, 1), repeat=2) if d != (0, 0) and (near == "moore" or 0 in d)]
    for state, pose, e in zip(ms.index[:, 0].tolist(), ms.cells.tolist(), ms.energies.tolist()):
        shifted = unbound[state]
        for (r, c), s in zip(pose, (0, 2, -2)):
            for i, j in steps:
                q = grid[r + i][c + j] if 0 <= r + i < 8 and 0 <= c + j < 8 else 0
                if q == 0:
                    continue
                shifted += w if s else -h
                shifted += (w if abs(q) == 2 else -h) * both
                if s and abs(q) == 2:
                    shifted += m.alpha * m.epsilon if q == -s else m.like_charge
                elif s == 0 and q == 1:
                    shifted += m.epsilon
        assert e == pytest.approx(shifted, abs=1e-6)


@pytest.mark.parametrize("shapes", ["triangle", "chain"])
def test_annealing_uses_the_same_energies(shapes):
    m = tl.EnergyModel(omega=0.4, eta=0.3)
    lattice, lig, T, n = load("default").solvated(4), tl.Ligand("H+-", shapes), 800.0, 40000
    assert 0 < int((lattice.grid == 0).sum()) < int((lattice.grid == 3).sum())
    ms = tl.scan(lattice, lig, m)
    run = tl.anneal(lattice, lig, m, [T], steps_per_stage=400, chains=n, jump=0.2)
    s, r, c = run.final_pose.T
    full = ms.counts.double().permute(1, 2, 3, 0) @ m.coefficients
    assert ms.valid[s, r, c].all() and torch.allclose(full[s, r, c], run.final_energy)
    seen = torch.zeros(ms.valid.shape, dtype=torch.float64)
    seen.index_put_((s, r, c), torch.ones(n, dtype=torch.float64), accumulate=True)
    expected = ms.probabilities(T) * n
    chi2, dof = float(((seen[ms.valid] - expected) ** 2 / expected).sum()), ms.n_states - 1
    assert expected.min() > 5 and abs(chi2 - dof) < 4 * (2 * dof) ** 0.5


def test_identities_with_a_solvent_reference():
    """dU = d(dF/T)/d(1/T) when the unbound ligand has several energy levels (chain)."""
    ms = tl.scan(load("default").solvated(), tl.Ligand("H+-", "chain"),
                 tl.EnergyModel(neighbours="moore", omega=0.8))
    assert len(ms.reference_levels[0]) > 1
    T = torch.linspace(80, 1500, 30, dtype=torch.float64, requires_grad=True)
    b = tl.binding_thermodynamics(ms, T)
    (slope,) = torch.autograd.grad(b.dF.sum(), T, retain_graph=True)
    assert torch.allclose(-slope, b.dS, atol=1e-10)
    assert torch.allclose(b.dF, b.dU - T * b.dS, atol=1e-10)


def test_parameter_scan_keeps_omega():
    ms = tl.scan(load("two_sites").solvated(), model=tl.EnergyModel(omega=0.2, eta=0.6))
    grid = tl.parameter_scan(ms, 300, [-0.3, -0.7], [2, 3])
    one = tl.scan(ms.lattice, model=replace(ms.model, epsilon=-0.7, alpha=2))
    assert float(grid.F[1, 0, 0]) == pytest.approx(float(tl.thermodynamics(one.energies, 300).F))


def test_solvated_and_bad_input():
    lattice = load("default")
    wet = lattice.solvated()
    assert wet.has_water and not lattice.has_water
    assert torch.equal(wet.grid == 3, lattice.grid == 0)
    assert "~" in str(wet)
    on, off = (tl.scan(wet, model=tl.EnergyModel(sites="overlap", omega=0.3, receptor_water=b))
               for b in (True, False))
    assert torch.equal(on.energies, off.energies)  # no neighbours to lose water in this reading


def test_default_model_buries_the_hydrophobic_site():
    """The case that motivated eta: on a globular protein in water the best pose of H+- paired both
    charges and left H in the water."""
    protein, lig = load("globular_receptor").solvated(), tl.Ligand("H+-")

    def wall_contacts(model):
        ms = tl.scan(protein, lig, model)
        return {int(ms.contacts[i, 0]) for i in ms.ground_states()}

    assert wall_contacts(tl.EnergyModel(eta=0)) == {0}
    assert wall_contacts(tl.EnergyModel()) == {2}


def test_dry_lattice_with_solvent_warns():
    with pytest.warns(UserWarning, match="solvated"):
        tl.scan(load("default"))
