# HMC-MTK — hybrid Monte Carlo driver for the MD-MTK library

Fortran 2008 program: hybrid Monte Carlo with umbrella sampling on cluster and crystal
sizes. The MD engine is the MD-MTK library (`../md_mtk_mpi`, installed in `~/.local`),
used through the module `md_mtk`. What the program does, its input keys and its output
files are described in `README.md`; this file holds what is not obvious from there.

## Build and run

```bash
make                                              # bin/simulate; objects and modules in build/
cd examples/nacl/sequential
mpirun -np 4 ../../../bin/simulate input.json     # the input file name is compulsory
```

`build/Makefile` is the real Makefile (sources through `VPATH = ../src`); the top one
passes `all`, `info`, `clean` on. A new source file needs its object in `OBJECTS` and a
dependency line. make does not notice an edit made in the same second as the object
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
| `order_parameter.f90` (+ `_read`) | `base_op`, `read_ops`, `read_types` |
| `steinhardt.f90`, `coordination_number.f90` | Concrete order parameters |
| `classifier.f90` (+ `_read`), `svm.f90` | `base_classifier` and the linear SVM |
| `cluster.f90`, `crystal.f90` | Largest cluster; largest crystal in it |
| `spherical_harmonics.f90`, `utils.f90` | Y_lm, Wigner 3j, `IdentifyLargestCluster` |

**Submodules break circular dependencies.** A reader has to name the concrete types,
whose modules use the module of the abstract type. So the reader is declared in the
parent module and its body is in a submodule (`*_read.f90`) that uses the concrete
modules. Follow this pattern for a new move, order parameter or classifier.

`hmc` holds everything of a simulation: the MD engine `mtk`, the moves, the order
parameters `cluster_op`, and `current` and `trial` (type `properties`: sizes and
per-atom flags). A move receives the `hmc` object; the move is itself part of
`sim%MC_Move`, so both dummy arguments of `execute` have the `target` attribute.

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
- A change to cluster, order parameter or crystal code: recompute the sizes
  independently from the positions in `dump.N.xyz` and compare with the log.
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
