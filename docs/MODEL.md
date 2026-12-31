# The model, and what was checked

## Energy

    E = ε n_hydrophobic + α ε n_opposite + ε_like n_like + ω ε n_water

A ligand site feels the 8 cells around it (diagonals weigh the same). `n_hydrophobic` counts
H sites next to state 1, `n_opposite` counts charged sites next to the opposite charge, and
`n_like` counts like charges. The draft has no like-charge term, so `ε_like` is 0 by default.
`n_water` is the solvent term described next; ω is 0 by default, which is the draft's model.

## Solvent

State 3 is an empty cell that holds water. The rules proposed by A. S. Nascimento:

- water does not block the ligand, which displaces it;
- a hydrophobic ligand site gains nothing from water;
- a charged ligand site has a weak attraction to water: ω ε per contact, with ω < 1 < α;
- the unbound ligand is in water, and state 0 is now a dry, solvent-free cell.

Rules added to make this a complete model:

- **Contacts are counted after displacement.** A cell that the ligand covers holds no water, so a site
  does not count water under its own neighbour. In the triangle each site touches the other two, so
  a charged site in bulk water has 8 - 2 = 6 water contacts.
- **The reference is the ligand in bulk water**, on an open sheet of the receptor's size. For `H+-`
  its energy is U_ref = 12 ω ε, and ΔU = U - U_ref contains the price of desolvation. For the chain, U_ref is a
  thermal average over shapes.
- **Water lies beyond the edge of the lattice.** A sheet of only water then has ΔF = ΔU = ΔS = 0 exactly.
  The ligand still cannot leave the lattice.
- **Both sides lose water** (chosen by A. S. Nascimento). The receptor's charges attract water with the same ω, so the
  ligand also pays ω|ε| for each water contact that it takes from them. No new parameter.
  `receptor_water=False` counts only the water that the ligand loses.

With `sites="overlap"` a charged site gains ω ε from the water cell it covers, and has no neighbours to count.

### What the solvent does

In a receptor whose empty cells are all wet, solvent changes nothing but the pair energies. With
w = ω|ε|, energies measured from the unbound ligand are exactly those of the solvent-free model with

| Contact | No solvent | Solvent, ligand side only | Solvent, both sides (default) |
|---|---|---|---|
| hydrophobic site, state 1 | ε | ε | ε |
| charged site, state 1 | 0 | +w | +w |
| opposite charges | αε | αε + w | αε + 2w |
| like charges | ε_like | ε_like + w | ε_like + 2w |
| hydrophobic site, receptor charge | 0 | 0 | +w |

This is the usual exchange form of lattice contact energies. Three consequences:

1. An ion pair is worth forming in water only if ω < α/2 (ω < α if only the ligand loses water).
2. Like charges now cost something even with ε_like = 0, but only because of lost water.
3. **State 0 is what makes the solvent more than a change of parameters.** A dry cell next to a charged site costs w and
   gives nothing back, so a dry pocket penalises charges that a wet pocket does not.

### What it leaves out

- Water-water contacts, and any free energy for releasing water from a hydrophobic wall. In this model ε already
  stands for the hydrophobic effect, which is that release. A separate term would count it twice.
- Entropy of the water. ω ε is an energy that does not depend on temperature, so ΔU and ΔS are those of the model.
  Only ΔF should be compared with experiment, and only for trends.
- ω is not fitted to anything. Report results over a range of ω.

## Choices that change the science

The study uses the draft's model, which is the default throughout. The alternatives are kept because
each is one argument and a publication should say how much the results depend on them.

1. **Can the ligand sit on a charged receptor site?** In the draft and its notebook, 2 and -2 are
   occupied receptor atoms, felt by contact (`sites="contact"`, the default). With
   `sites="overlap"` they are empty charged sites instead: only 1
   blocks, and a ligand site gains energy from the cell it covers (H on 0: ε; charge on the
   opposite charge: αε).
2. **What shapes can the ligand take?** In the draft, the three sites fill any three cells of a 2 x 2
   block in any order: 24 states per position (4 triangles x 6 orders). Two "bonded" sites can then
   be diagonal neighbours, and a straight ligand is impossible. `shapes="chain"` is a true
   chain with unit bonds, bent or straight: 12 states per position.
3. **Neighbours**: 8 (`"moore"`, draft) or 4 (`"von_neumann"`).
4. **Like charges** cost nothing by default, so a + next to a + is as good as a + next to nothing.
5. **ε does not depend on temperature.** The hydrophobic effect is then purely energetic here, while
   in water near room temperature it is largely entropic. ΔU and ΔS describe the model, not water.

## Statistical mechanics

With microstates i (each labelled placement counted once):

    Q = Σ exp(-E_i/RT)    F = -RT ln Q    U = ⟨E⟩    S = (U - F)/T    Cv = (⟨E²⟩ - ⟨E⟩²)/RT²

No numerical derivative is taken. R = 8.314462618/4184 kcal/(mol K).

**Binding** quantities are differences from the same ligand on an open sheet with the size of the
receptor lattice, where nothing blocks or attracts it: Q_ref is the number of placements and
U_ref = 0. This is the draft's reference, except that the draft always uses 8 x 8.

- ΔF depends on the sheet's area, as any binding free energy depends on the standard
  concentration. Compare receptors only at equal lattice size, or convert to a stated standard
  state. For a closed pocket, Q itself does not depend on the size.
- Q covers every allowed pose, not only those in the pocket. On `default.lattice` much of the lattice
  is open space.
- With identical ligand sites (HHH), labelled placements are counted separately. This adds the same
  constant to S on both sides and cancels in ΔS.

## Scan by convolution

1. Receptor states * 3 x 3 neighbourhood: contacts a single site of each type would make in each cell.
2. These fields * one kernel per ligand state: contact counts of the whole ligand, for all states and
   positions at once. The same kernels applied to the blocked cells detect clashes.

The counts are integers. ε, α and T enter afterwards, so `parameter_scan` covers a whole
(ε, α, T) grid with one scan.

Speed, one run each on a 4-core CPU, random lattices, without the time to start Python:

| Lattice | Poses | C++ draft search | PyTorch scan |
|---|---|---|---|
| 8 x 8 | 204 | 0.4 ms | 1.3 ms |
| 32 x 32 | 3258 | 7.9 ms | 2.8 ms |
| 64 x 64 | 12246 | 80 ms | 3.1 ms |

At 8 x 8 the draft's search is faster. Part of its cost at larger sizes is a quadratic sort of the energies that
is needed only for the minimum. The gains of PyTorch are larger lattices, batches of
receptors (`pose_counts`), parameter scans, GPUs and shorter code. No GPU was available for testing.

## Simulated annealing

Metropolis sampling with symmetric moves (shift, pivot, jump), cooled geometrically from 1000 to
50 K. The chains never see the list of poses. 2000 chains, default energies, 40 temperatures:

| Lattice | Exact minimum (poses) | 200 steps | 2000 steps | 20000 steps | 20000, no jumps |
|---|---|---|---|---|---|
| default | -5.5 (1) | 50 % | 95 % | 100 % | 100 % |
| two_sites | -5.5 (2) | 68 % | 96 % | 100 % | 79 % |
| tight_buried_pocket | -5.5 (2) | 79 % | 100 % | 100 % | 100 % |
| big_pocket | -5.0 (2) | 39 % | 58 % | 80 % | 64 % |
| hydrophobic_pocket | -2.5 (14) | 97 % | 99 % | 100 % | 100 % |

Entries are the fraction of chains that end in a lowest-energy pose; the 95 % intervals are within
about 2.2 points. Two lessons for the paper: without jumps a chain cannot cross walls, so on
`two_sites` slower cooling does not help beyond 79 %; and `big_pocket` is hard because a
second basin at -4.5 lies only 0.5 kcal/mol above the minimum, behind a barrier of 2 kcal/mol
(found by merging all 228 poses in order of energy, along the shift and pivot moves).

## Validation

`pytest` checks:

- every pose and its energy against the compiled C++ draft, on all five lattices;
- F, U and S against the draft's single-temperature mode, for 5 parameter sets (to 1e-10,
  with the draft's gas constant);
- poses and energies against plain loops that share no code with the package, on random lattices,
  for both site models, both shape sets and both neighbourhoods;
- U = RT² dlnQ/dT, S = -dF/dT and Cv = dU/dT by automatic differentiation; the limits T → 0 and T → ∞;
- the annealing sampler at fixed temperature against exact Boltzmann probabilities (chi-square, 40000 chains);
- the viewer's JavaScript against the package (needs node).

For the solvent, `tests/test_solvent.py` checks:

- every pose on random receptors with states 0, 1, 2, -2 and 3 against plain loops that write the ligand over the
  water and then count all contacts;
- ω = 0 gives the solvent-free energies bit for bit, on all five lattices;
- a sheet of water binds nothing, and a hydrophobic ligand feels ω only through the receptor's charges;
- the pair energies in the table above, pose by pose;
- annealing with solvent against exact Boltzmann probabilities (chi-square, 20000 chains);
- ΔS = -d(ΔF)/dT by automatic differentiation, with a reference that has several energy levels.

## What differs from the C++ draft

The draft's single-temperature results are right and are reproduced. These parts are not:

1. **U and S in the temperature scan** come from a forward difference with a 25 K step. Free energies are
   right, but on `default.lattice` the errors in U are large (kcal/mol):

   | T (K) | U, draft | U, exact |
   |---|---|---|
   | 25 | -2.75 | -5.50 |
   | 100 | -4.39 | -5.50 |
   | 300 | -3.93 | -4.39 |
   | 1000 | -1.24 | -1.28 |

   -TS is wrong by the same amount with the opposite sign. ΔU, ΔS and Cv plots made in scan mode should be redone.
2. **Cv** reads one element past the end of its array at the last temperature.
3. **"BoltzS"** uses a pose list that grows at every temperature, so it counts each pose once per temperature
   (52560 instead of 438 on the default lattice).
4. **Monte Carlo** records and averages only accepted moves. Metropolis averages must count the old state
   again after a rejection. It also draws from the list of poses that the exhaustive search already found.
5. **The notebook's simulated annealing** starts again from the first pose in the list at each temperature,
   so nothing carries over from one temperature to the next. It is a set of separate runs.
6. **p(E)** is the probability of one microstate and leaves out how many share that energy.
7. **The open reference** is always 8 x 8, whatever the receptor's size.
8. **R** is 0.001985875, 0.067 % below the CODATA value.

## Route to quantum simulation

Nothing quantum is implemented or tested yet. The code is arranged so that the next step can start from it:

- **Index register.** `states.cost_vector(blocked_energy)` returns the energies on a
  power-of-two register, `state * H * W + row * W + col`. It is the diagonal of the cost Hamiltonian for a
  search such as QAOA or Grover minimum finding. An 8 x 8 lattice with 24 states needs 11 qubits, which
  is a small state-vector simulation. The exhaustive scan supplies the exact answer to test against. But this vector is
  computed classically first, so it demonstrates the method and offers no speed-up.
- **One qubit per (site, cell).** With x[a, r] = 1 when ligand site a is in cell r, the energy is linear:
  Σ φ_a(r) x[a, r], where φ is what `scan.site_fields` gives. The constraints are quadratic: one cell per site,
  and for the triangle every pair of sites in different, touching cells (three mutually touching cells
  always lie in one 2 x 2 block). The problem is therefore an exact QUBO, with no list of poses. The default
  lattice has 31 free cells, so 93 qubits: too many for a full state vector. The solvent keeps this form: in the
  triangle all sites touch, so the correction for covered water is linear as well.

A search finds the ground state. The partition function needs thermal averages, which is a separate and
harder quantum task. Decide which one the project is about.
