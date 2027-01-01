"""Thermodynamics from the partition function, with no numerical derivative.

    ln Q = ln sum_i g_i exp(-E_i / RT)      F = -RT ln Q
    U    = <E>                              S = (U - F) / T
    Cv   = (<E^2> - <E>^2) / (R T^2)

Binding quantities are differences from the same ligand on an open sheet of the same
size where nothing blocks it. Without solvent, Q_ref = number of placements and U_ref = 0.
With solvent the sheet is all water, so U_ref is the energy of the ligand's water contacts.
"""

from __future__ import annotations

from dataclasses import dataclass

import torch

from .scan import Microstates

R_CODATA = 8.31446261815324 / 4184  # kcal/(mol K), CODATA 2018 (exact in the 2019 SI)
R_DRAFT = 0.001985875  # the value typed in the C++ draft, 0.067 % lower


@dataclass(frozen=True)
class Thermo:
    """Absolute values, per temperature. kcal/mol; S and Cv in kcal/(mol K)."""

    T: torch.Tensor
    lnQ: torch.Tensor
    F: torch.Tensor
    U: torch.Tensor
    S: torch.Tensor
    Cv: torch.Tensor


@dataclass(frozen=True)
class BindingThermo(Thermo):
    """Adds the differences from the open sheet, K = Q / Q_ref, and the unbound U."""

    dF: torch.Tensor
    dU: torch.Tensor
    dS: torch.Tensor
    K: torch.Tensor
    U_ref: torch.Tensor

    @property
    def minus_TdS(self) -> torch.Tensor:
        return -self.T * self.dS

    def to_csv(self, path) -> None:
        names = ["T", "lnQ", "F", "U", "S", "Cv", "dF", "dU", "dS", "minus_TdS", "K", "U_ref"]
        columns = [getattr(self, name).tolist() for name in names]
        with open(path, "w") as out:
            out.write(",".join(names) + "\n")
            out.writelines(",".join(f"{v:.10g}" for v in row) + "\n" for row in zip(*columns))


def thermodynamics(
    energies: torch.Tensor,
    temperatures,
    degeneracy: torch.Tensor | None = None,
    gas_constant: float = R_CODATA,
) -> Thermo:
    """Thermodynamics of states with `energies` (..., n) at each temperature (T,).
    Results have shape (..., T). `degeneracy` (n,) counts states that share an energy."""
    T = torch.atleast_1d(torch.as_tensor(temperatures, dtype=torch.float64))
    if energies.shape[-1] == 0:
        raise ValueError("no allowed microstate: the ligand does not fit on this lattice")
    if not bool((T > 0).all()):
        raise ValueError("temperatures must be above 0 K")
    RT = gas_constant * T
    log_weights = -energies[..., None, :] / RT[:, None]
    if degeneracy is not None:
        log_weights = log_weights + degeneracy.double().log()
    lnQ = torch.logsumexp(log_weights, -1)
    p = torch.exp(log_weights - lnQ[..., None])
    U = (p * energies[..., None, :]).sum(-1)
    variance = (p * (energies[..., None, :] - U[..., None]) ** 2).sum(-1)
    F = -RT * lnQ
    return Thermo(T, lnQ, F, U, (U - F) / T, variance / (RT * T))


def binding_thermodynamics(
    states: Microstates, temperatures, gas_constant: float = R_CODATA
) -> BindingThermo:
    t = thermodynamics(states.energies, temperatures, gas_constant=gas_constant)
    levels, g = states.reference_levels
    ref = thermodynamics(levels, temperatures, g, gas_constant)
    return BindingThermo(
        **vars(t),
        dF=t.F - ref.F,
        dU=t.U - ref.U,
        dS=t.S - ref.S,
        K=torch.exp(t.lnQ - ref.lnQ),
        U_ref=ref.U,
    )


def density_of_states(states: Microstates) -> tuple[torch.Tensor, torch.Tensor]:
    """Distinct energy levels and the number of microstates in each."""
    levels, g = torch.unique((states.energies * 1e9).round(), return_counts=True)
    return levels / 1e9, g


def parameter_scan(
    states: Microstates, temperatures, epsilons, alphas, gas_constant: float = R_CODATA
) -> Thermo:
    """Thermodynamics on a grid (epsilon, alpha, T), from the one scan already done.
    The like-charge energy, omega and eta stay at the values of `states.model`.
    Microstates with the same contact counts are merged first."""
    combos, g = torch.unique(states.contacts, dim=0, return_counts=True)
    eps = torch.atleast_1d(torch.as_tensor(epsilons, dtype=torch.float64))
    alp = torch.atleast_1d(torch.as_tensor(alphas, dtype=torch.float64))
    eps, alp = torch.meshgrid(eps, alp, indexing="ij")
    like = torch.full_like(eps, states.model.like_charge)
    water = (states.model.omega * eps, -states.model.eta * eps)
    coefficients = torch.stack([eps, alp * eps, like, *water], -1)
    return thermodynamics(coefficients @ combos.double().T, temperatures, g, gas_constant)
