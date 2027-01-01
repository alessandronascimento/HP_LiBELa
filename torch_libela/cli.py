"""Command line: `torch-libela LATTICE [options]`. Flags follow the C++ draft."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import torch

from .anneal import anneal, geometric_schedule
from .energy import EnergyModel
from .lattice import Lattice
from .ligand import Ligand
from .scan import scan
from .thermo import binding_thermodynamics
from .viewer import write_viewer

DEFAULT = EnergyModel()


def main(argv=None) -> None:
    p = argparse.ArgumentParser(prog="torch-libela", description=__doc__)
    p.add_argument("lattice", help="text file: 'rows cols', then the site states")
    p.add_argument("--ligand", default="H+-", help="three sites out of H, + and - (default H+-)")
    p.add_argument("--shapes", choices=["triangle", "chain"], default="triangle")
    p.add_argument("--sites", choices=["contact", "overlap"], default="contact")
    p.add_argument("-e", "--epsilon", type=float, default=-0.5, help="kcal/mol (default -0.5)")
    p.add_argument("-a", "--alpha", type=float, default=3.0, help="charge factor (default 3)")
    p.add_argument("--neighbours", choices=["von_neumann", "moore"], default=DEFAULT.neighbours,
                   help="4 or 8 neighbouring cells (default von_neumann)")
    p.add_argument("--like-charge", type=float, default=DEFAULT.like_charge,
                   help="kcal/mol per like pair (default %(default)s)")
    p.add_argument("-w", "--omega", type=float, default=DEFAULT.omega,
                   help="gain of a charged site per water contact, as a fraction of epsilon (default %(default)s)")
    p.add_argument("--eta", type=float, default=DEFAULT.eta,
                   help="penalty of a hydrophobic site per water contact, as a fraction of epsilon "
                   "(default %(default)s)")
    p.add_argument("--dry", action="store_true",
                   help="keep empty cells (0) dry. By default a lattice without water cells (3) is "
                   "filled with water, unless omega and eta are 0")
    p.add_argument("--receptor-water", action=argparse.BooleanOptionalAction, default=True,
                   help="also count the water that the ligand takes from receptor atoms")
    p.add_argument("-t", "--temperature", type=float, default=300.0, help="K (default 300)")
    p.add_argument("-i", "--ti", type=float, default=25.0, help="scan: first temperature")
    p.add_argument("-f", "--tf", type=float, default=3000.0, help="scan: last temperature")
    p.add_argument("-d", "--dt", type=float, default=25.0, help="scan: step")
    p.add_argument("--anneal", action="store_true", help="also run simulated annealing")
    p.add_argument("--steps", type=int, default=50, help="annealing steps per temperature")
    p.add_argument("--chains", type=int, default=1000)
    p.add_argument("--jump", type=float, default=0.05, help="probability of a jump move")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--device", default="cpu", help="cpu, cuda or mps")
    p.add_argument("-o", "--out", type=Path, help="folder for the CSV, figures and viewer")
    a = p.parse_args(argv)

    lattice = Lattice.from_file(a.lattice)
    ligand = Ligand(a.ligand, a.shapes)
    model = EnergyModel(a.epsilon, a.alpha, a.like_charge, a.sites, a.neighbours,
                        a.omega, a.eta, a.receptor_water)
    if model.has_solvent and not lattice.has_water and not a.dry:
        lattice = lattice.solvated()
        print("no water cells in the file: empty cells were filled with water (--dry keeps them dry)")
    states = scan(lattice, ligand, model, a.device)
    b = binding_thermodynamics(states, a.temperature)
    ground = states.ground_states()

    print(f"{lattice.name}  ({lattice.shape[0]} x {lattice.shape[1]})\n{lattice}\n")
    print(f"ligand {ligand.label} ({ligand.shapes}), epsilon {a.epsilon}, alpha {a.alpha}, like charges {a.like_charge}, "
          f"omega {a.omega}, eta {a.eta}, {a.neighbours}")
    print(f"microstates      {states.n_states} (open sheet: {states.reference_states})")
    print(f"lowest energy    {float(states.energies.min()):.4f} kcal/mol, {len(ground)} pose(s)")
    for i in ground[:5].tolist():
        print("  pose           ", " ".join(f"{s}({r},{c})" for s, (r, c) in zip(ligand.label, states.cells[i].tolist())))
    print(f"at {a.temperature:g} K (kcal/mol)")
    for name, value in (("lnQ", b.lnQ), ("F", b.F), ("U", b.U), ("-TS", -b.T * b.S),
                        ("dF bind", b.dF), ("dU bind", b.dU), ("-TdS bind", b.minus_TdS), ("U unbound", b.U_ref)):
        print(f"  {name:<10} {float(value):12.6f}")

    run = None
    if a.anneal:
        run = anneal(lattice, ligand, model, geometric_schedule(), a.steps, a.chains, a.jump, a.seed, a.device)
        p_end, lo, hi = run.success(float(states.energies.min()))
        print(f"annealing: lowest energy seen {float(run.best_energy.min()):.4f}; "
              f"{100 * p_end:.1f} % of {a.chains} chains end there (95 % interval {100 * lo:.1f} to {100 * hi:.1f})")

    if a.out:
        matplotlib.use("Agg")
        from . import plots

        a.out.mkdir(parents=True, exist_ok=True)
        T = torch.arange(a.ti, a.tf + a.dt / 2, a.dt, dtype=torch.float64)
        binding_thermodynamics(states, T).to_csv(a.out / "thermodynamics.csv")
        plots.overview(states, a.temperature).savefig(a.out / "overview.png", dpi=200)
        if run:
            plots.annealing(states, {f"{a.steps} steps/stage": run}).savefig(a.out / "annealing.png", dpi=200)
            plots.annealing_movie(states, run).save(a.out / "annealing.gif", writer="pillow", fps=15)
        if len(ligand.types) == 3:
            write_viewer(a.out / "viewer.html", [lattice], ligand, model, a.temperature)
        print(f"files written to {a.out}")


if __name__ == "__main__":
    main()
