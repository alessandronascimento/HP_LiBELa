from pathlib import Path

import pytest
import torch

import torch_libela as tl

LATTICES = Path(__file__).parent.parent / "lattices"
NAMES = sorted(p.stem for p in LATTICES.glob("*.lattice"))


def load(name):
    return tl.Lattice.from_file(LATTICES / f"{name}.lattice")


@pytest.mark.parametrize("shapes", ["triangle", "chain"])
def test_constant_temperature_samples_boltzmann(shapes):
    """At fixed T the final poses of independent chains must follow exp(-E/RT)."""
    lattice, T, n = load("default"), 600.0, 40000
    ms = tl.scan(lattice, tl.Ligand("H+-", shapes), tl.EnergyModel.draft())
    run = tl.anneal(lattice, ms.ligand, ms.model, temperatures=[T], steps_per_stage=600, chains=n, jump=0.2)
    s, r, c = run.final_pose.T
    seen = torch.zeros(ms.valid.shape, dtype=torch.float64)
    seen.index_put_((s, r, c), torch.ones(n, dtype=torch.float64), accumulate=True)
    assert seen[~ms.valid].sum() == 0
    expected = ms.probabilities(T) * n
    assert expected.min() > 5
    chi2 = float(((seen[ms.valid] - expected) ** 2 / expected).sum())
    dof = ms.n_states - 1
    assert abs(chi2 - dof) < 4 * (2 * dof) ** 0.5
    # The reported energy of each chain is the energy of its reported pose.
    full = ms.counts.double().permute(1, 2, 3, 0) @ ms.model.coefficients
    assert torch.allclose(full[s, r, c], run.final_energy)


@pytest.mark.parametrize("name", NAMES)
def test_annealing_finds_exact_minimum(name):
    for model, lattice in ((tl.EnergyModel.draft(), load(name)), (tl.EnergyModel(), load(name).solvated())):
        check_minimum(lattice, model)


def check_minimum(lattice, model):
    ms = tl.scan(lattice, model=model)
    run = tl.anneal(lattice, model=model, steps_per_stage=200, chains=300)
    lowest = float(ms.energies.min())
    assert float(run.best_energy.min()) == pytest.approx(lowest)
    assert (run.best_energy >= lowest - 1e-9).all()
    low, p, high = run.success(lowest)[1], run.success(lowest)[0], run.success(lowest)[2]
    assert low <= p <= high and p > 0.5


def test_seed_and_trace():
    a, b = (tl.anneal(load("default"), chains=8, seed=3) for _ in range(2))
    assert torch.equal(a.trace_pose, b.trace_pose)
    assert len(a.trace_energy) == 40 * 50


def test_no_room_is_an_error():
    with pytest.raises(ValueError, match="fit"):
        tl.anneal(tl.Lattice(torch.ones(3, 3)), chains=4)
