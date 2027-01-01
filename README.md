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
model = tl.EnergyModel(epsilon=-0.5, alpha=3.0)    # kcal/mol; solvent is on by default
lattice = lattice.solvated()                       # water in every empty cell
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

Water cells (`3`) are displaced by the ligand. A charged site gains ω|ε| per contact with water, and a hydrophobic site pays η|ε|,
on the ligand and on the receptor. The unbound ligand is in bulk water, so binding includes desolvation of both sides and
the burial of hydrophobic surface. `0` is a dry cell, so fill a receptor that stands in water:

```python
protein = tl.Lattice.from_file("lattices/globular_receptor.lattice").solvated()
b = tl.binding_thermodynamics(tl.scan(protein, ligand), 300.0)
```

The command line does this by itself when the file has no water cell (`--dry` prevents it).
[docs/MODEL.md](docs/MODEL.md#solvent) has the rules, the options and what they imply.

## Changes in 0.3.0

- New penalty η for hydrophobic atoms in contact with water (default 0.5).
- New defaults: 4 neighbours, like charges repel (1.5 kcal/mol), ω = 0.1. They are the same in Python, on the command line
  and in the interactive page.
- `tl.EnergyModel.draft()` gives the model of versions 0.1 and 0.2 and of the C++ draft.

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
