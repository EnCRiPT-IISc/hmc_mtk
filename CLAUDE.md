# HMC-MTK — hybrid Monte Carlo driver for the MD-MTK library

Fortran 2008 program: hybrid Monte Carlo with umbrella sampling on cluster and crystal
sizes and on further collective variables. The MD engine is the MD-MTK library (`../md_mtk_mpi`, installed in `~/.local`),
used through the module `md_mtk`. What the program does, its input keys and its output
files are described in `README.md`; this file holds what is not obvious from there.

## Build and run

```bash
make                                              # bin/simulate; objects and modules in build/
cd examples/nacl/sequential
mpirun -np 4 ../../../bin/simulate input.json     # the input file name is compulsory
```

`build/Makefile` is the real Makefile (sources through `VPATH`: `../src` and its folders
`op`, `classifier`, `cv`); the top one passes `all`, `info`, `clean` on. A new source
file needs its object in `OBJECTS` and a dependency line; a new source folder also needs
an entry in `VPATH`. make does not notice an edit made in the same second as the object
file: remove the `.o` if a change seems ignored.

If the library is rebuilt, run `make install` in `../md_mtk_mpi`: every object here
depends on the installed `md_mtk.mod`.

## Structure

| File | Role |
|---|---|
| `main.f90` | MPI set-up, sequential or parallel mode, checks of the `md.N.json` files |
| `input.f90` | What main reads before a simulation exists (`ReadMPIConfig`, file names) |
| `montecarlo.f90` | Types `hmc`, `properties`, `base_move`; `init`, `execute`, `finalize` |
| `montecarlo_read.f90` | Submodule: `read_input`, `read_moves`, `read_from_mtk` |
| `montecarlo_properties.f90` | Submodule: `compute_properties`, `compute_bias` |
| `montecarlo_output.f90` | Submodule: `print_log`, `save_properties`, `dump` |
| `verlet.f90`, `replica_exchange.f90` | The moves |
| `order_parameter.f90` | `base_op`, `read_ops`, `read_types` |
| `op/steinhardt.f90`, `op/coordination_number.f90`, `op/order_parameter_read.f90` | Concrete order parameters and their reader |
| `classifier.f90` | `base_classifier`, `read_classifier` |
| `classifier/svm.f90`, `classifier/classifier_read.f90` | The linear SVM and the reader |
| `collective_variable.f90` | `base_cv`, `read_cvs`, centroid and distance helpers |
| `cv/radius.f90`, `cv/min_solvent.f90`, `cv/collective_variable_read.f90` | Concrete collective variables and their reader |
| `cluster.f90`, `crystal.f90` | Largest cluster; largest crystal in it |
| `spherical_harmonics.f90`, `utils.f90` | Y_lm, Wigner 3j, `IdentifyLargestCluster` |

**Submodules break circular dependencies.** A reader has to name the concrete types,
whose modules use the module of the abstract type. So the reader is declared in the
parent module and its body is in a submodule (`*_read.f90`) that uses the concrete
modules. Follow this pattern for a new move, order parameter, classifier or collective
variable. The abstract types stay in `src/`; the concrete order parameters, classifiers
and collective variables, which depend on the application, are in `src/op`,
`src/classifier` and `src/cv` with their reader.

`hmc` holds everything of a simulation: the MD engine `mtk`, the moves, the order
parameters `cluster_op`, the collective variables `cv`, and `current` and `trial` (type
`properties`: sizes, per-atom flags and the values of the collective variables). A move
receives the `hmc` object; the move is itself part of `sim%MC_Move`, so both dummy
arguments of `execute` have the `target` attribute.

A collective variable has `read_params` (called by `read_cvs`, after it has set `name`),
`init(mtk)` (called by `hmc%init` on all ranks, after `read_from_mtk`) and `compute`.

**Order of reading.** `ReadMPIConfig` and `read_input` read the entries in the order of
the keys in the example inputs: `sim_type`, `md input prefix`, `temperature`,
`number of moves`, `moves`, `display frequency`, `dump frequency`, `cluster`, `OP`,
`crystal`, `CV`, `umbrella sampling`. Keep the code, the examples and the README sample
in this order. `CV` must be read before `umbrella sampling`, whose members hold
`kn, n0, km, m0` and then optional pairs for the first collective variables; all members
must have the same length.

`old_codes/` holds the modules of the earlier design. They are not built; do not use
them as a guide to the present code.

## Things that are easy to get wrong

- **Collective calls.** `mtk%neighbors`, `mtk%positions`, `mtk%set_positions`,
  `mtk%save_state`, `mtk%restore_state`, `mtk%run`, `mtk%energy` and `mtk%write_config`
  must be called on every rank of the simulation. A routine that calls one of them
  (`compute_cluster`, `compute_crystal`, the `compute` of an order parameter, `dump`,
  `compute_properties`) must itself be called on all ranks, outside `if(rank == 0)`,
  and must make the call before any early return. An early return on some ranks hangs
  the run.
- **A collective variable makes no collective call.** `compute_properties` gathers the
  positions once on all ranks and calls `compute` of each collective variable on rank 0
  only. A collective variable holds its parameters, not its value: the values are in
  `sim%current%cv` and `sim%trial%cv`.
- **Bias and replica exchange.** Whatever enters `compute_bias` must be sent to the
  partner in `replica_exchange.f90` (now the two sizes and the collective variables).
- **Sequential mode reads the input once per simulation** into the same `hmc` object.
  An allocatable component of `hmc` is still allocated from the previous simulation:
  use an `intent(out)` argument, an assignment that reallocates, or deallocate first. A
  bare `allocate` passes a one-simulation test and stops at the second simulation.
- **`cls_data` format.** One record per move: cluster size, crystal size, number of
  collective variables (integers), their values, the bias (`real(pr)`). The count is
  written even when it is zero.
- **Results are on rank 0 only.** Neighbour lists, positions, flags, sizes, order
  parameter values and the bias are filled on rank 0; on the other ranks arrays are
  allocated but empty or zero. Decisions are taken on rank 0 and broadcast.
- **Precision.** `pr` is single precision; energies are `dp`. Steinhardt sums are done
  in `dp` and stored in `pr`.
- **One MD engine per process.** There is a single `md_system`; in sequential mode it is
  initialized once and reused by every simulation.
- **Stale values.** The order parameters hold the values of the configuration for which
  `compute_properties` was last called, which is the trial one even after a rejection.
  `sim%current` is what describes the current configuration.
- **Runs are not reproducible across rank counts** in the last digits: a different
  decomposition changes the summation order, and trajectories then diverge. Compare
  logs only between runs on the same number of ranks.

## Checking a change

There is no test suite. What has been used:

- Build, then run both examples for a few moves in a **copy outside the repository**
  (reduce `"number of moves"`, set the frequencies to 1) and compare `SimulationLog.N`,
  `cls_data.N` and `dump.N.xyz` with a run of the previous version on the same number
  of ranks. A refactoring must leave them identical.
- A change to cluster, order parameter, crystal or collective variable code: recompute
  the sizes and the collective variables independently from the positions in
  `dump.N.xyz` and compare with the log (the dump has 4 decimals, so distances agree to
  0.0001). numpy is not installed for `python3` on this machine: write the check in
  plain Python. The local `lql` needs no spherical harmonics there: by the addition
  theorem q_l(i)·q_l(j)* is the mean of P_l(cos angle) over the pairs of bonds of i and j.
- A change to an input entry: test sequential mode with two simulations, not one, and
  the messages for a wrong or missing entry.
- Reference values for a perfect rock-salt lattice of 512 ions (neighbours of both
  species, first shell): q4 0.763763, q6 0.353553, w4 0.159317, w6 0.013161,
  lq4 = lq6 = 1, coordination number 6.

Do not run the examples inside `examples/`: a run overwrites output files there, and a
sequential run writes `config.N.json`, which are the starting files of the parallel
example.

## Performance (Apple M-series, 4 ranks, nacl example, 6,040 atoms)

With trajectories of 100 steps of 1 fs a move takes about 0.31 s, of which 98.5% is the
MD trajectory. `restore_state` (rejected moves) is about 12 ms, and all the cluster,
order parameter and crystal code together about 0.5 ms per move. Inside the library half
of the time is real-space Coulomb. Optimising the driver code is not worthwhile.

Energy conservation gives an acceptance of about 0.88 on its own at 1 fs (0.92 at
0.5 fs); the overall acceptance is set by the bias.

## Conventions

- Comments start with `!**` and say what the code is for, in full sentences.
- Error messages name the routine or the input entry, then `error stop`. Problems found
  before the MD engine starts end the program on all ranks through `MPI_Finalize`.
- Commits go directly on `main`, with a subject line and a body that says what changed
  for a user of the code.
