# torch-LiBELa

[![tests](https://github.com/alessandronascimento/HP_LiBELa/actions/workflows/tests.yml/badge.svg)](https://github.com/alessandronascimento/HP_LiBELa/actions/workflows/tests.yml)
[![Open the interactive notebook in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/alessandronascimento/HP_LiBELa/blob/master/notebooks/interactive_explorer.ipynb)

Exact binding thermodynamics of a three-site ligand on a 2D lattice receptor, in PyTorch.
A rewrite of the C++ draft by A. S. Nascimento (IFSC/USP).

The program places the ligand in every rotational and translational state, sums the
partition function, and derives F, U, S and Cv from it. Simulated annealing on the same
energy model shows whether a guided search finds the same minimum.

![Lowest-energy pose, energy and occupancy maps, and thermodynamics of the default lattice](docs/images/overview.png)

## Install

    pip install git+https://github.com/alessandronascimento/HP_LiBELa

needs Python 3.10 or later and installs torch, numpy and matplotlib. To work on the code:

    git clone https://github.com/alessandronascimento/HP_LiBELa
    cd torch-LiBELa
    pip install -e ".[dev]"  # adds pytest and ruff
    pytest                   # under a minute on a laptop CPU

## Notebooks

- `notebooks/interactive_explorer.ipynb`: the interactive page inside a notebook. Edit the receptor
  with the mouse, change the ligand, energies and temperature, and watch the annealing.
- `notebooks/torch_libela.ipynb`: the same calculations step by step in Python.

## Use

    torch-libela lattices/default.lattice --anneal -o results

prints the binding thermodynamics at 300 K and writes `thermodynamics.csv` (25 to 3000 K),
`overview.png`, `annealing.png`, `annealing.gif` and `viewer.html`. The flags `-e`, `-a`, `-t`,
`-i`, `-f` and `-d` mean what they meant in the draft. `torch-libela -h` lists all.

```python
import torch_libela as tl

lattice = tl.Lattice.from_file("lattices/default.lattice")
ligand = tl.Ligand("H+-")                          # or [0, 2, -2], as in the draft
model = tl.EnergyModel(epsilon=-0.5, alpha=3.0)    # kcal/mol; add omega=0.2 for solvent
states = tl.scan(lattice, ligand, model)           # every pose; device="cuda" also works

b = tl.binding_thermodynamics(states, 300.0)
print(b.dF, b.dU, b.minus_TdS)

run = tl.anneal(lattice, ligand, model)
print(run.success(float(states.energies.min())))   # fraction of chains, 95 % interval
```

`viewer.html` opens in any browser with no installation. It recounts all poses as you edit
the receptor, the ligand, the energies or the temperature, and it anneals live.

## Lattice files

    8 8
    1  1  1  1  0  0  0  0
    ...

Rows and columns, then the states: `0` empty, `1` occupied and hydrophobic, `2` positive,
`-2` negative, `3` empty and filled with water. `#` starts a comment.

## Solvent

Water cells (`3`) attract the ligand's charged sites with energy ωε per contact and are displaced by the ligand.
The unbound ligand is in bulk water, and the receptor's charges attract water too, so binding includes
the cost of desolvating both sides. `0` is then a dry cell.

```python
wet = lattice.solvated()                       # water in every empty cell
model = tl.EnergyModel(omega=0.2)              # omega = 0 (default) is the model without solvent
b = tl.binding_thermodynamics(tl.scan(wet, ligand, model), 300.0)
```

On the command line, a lattice with water cells uses ω = 0.2 unless `--omega` says otherwise.
[docs/MODEL.md](docs/MODEL.md#solvent) has the rules, the options and what they imply.

## Layout

| File | Content |
|---|---|
| `lattice.py`, `ligand.py`, `energy.py` | the physical model, and nothing else |
| `scan.py` | exhaustive scan by two convolutions |
| `thermo.py` | partition function, F, U, S, Cv, binding differences, parameter scans |
| `anneal.py` | simulated annealing, many chains at once |
| `plots.py`, `viewer.py`, `viewer.html` | figures, movie, interactive page |

[docs/MODEL.md](docs/MODEL.md) states the model, its open choices, what was validated, what
differs from the draft, and the route to quantum simulation.

## Citing and license

`CITATION.cff` holds the citation; GitHub shows it under "Cite this repository". Licensed under GPL-3.0,
as the C++ draft.
