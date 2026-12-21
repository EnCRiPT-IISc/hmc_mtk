# HMC-MTK

Hybrid Monte Carlo with umbrella sampling for nucleation studies, written in Fortran.
The molecular dynamics is done by the MD-MTK library; this program
supplies the Monte Carlo moves, the order parameters and the bias.

Each Monte Carlo move is a short constant-energy MD trajectory from fresh
Maxwell-Boltzmann velocities, accepted or rejected with the Metropolis test. The bias
acts on two sizes that are computed after every move:

- the **cluster size**: the number of atoms in the largest cluster,
- the **crystal size**: the number of atoms in the largest crystal inside that cluster.

Several bias windows can be run one after the other, or side by side with replica
exchange between neighbouring windows.

## Requirements

- The MD-MTK library, installed with `make install` in its folder (by default under
  `~/.local`).
- [json-fortran](https://github.com/jacobwilliams/json-fortran).
- An MPI Fortran compiler. Supported: macOS with gfortran and Open MPI (`mpifort`),
  Linux with Intel oneAPI (`mpiifx`).

## Build

```bash
make            # builds bin/simulate
make info       # shows the compiler, flags and paths in use
make clean
```

The build is described in `build/Makefile`; the `Makefile` in the top folder passes its
targets on to it. Settings for one machine (another `PREFIX` for the library, extra
flags) go in an untracked `build/Makefile.local`:

```make
PREFIX = /opt/md_mtk
EXTRA_F_FLAG = -g
```

## Run

The name of the input file is the only argument and is compulsory:

```bash
cd examples/nacl/sequential
mpirun -np 4 ../../../bin/simulate input.json
```

The program is run in the folder that holds the input files. In parallel mode the number
of ranks must be a multiple of the number of simulations; the ranks are divided equally
among them.

## Input file

```json
{
"sim_type"          : "parallel",
"md input prefix"   : "md",
"umbrella sampling" : [[0.01, 40, 0.05, 10],
                       [0.01, 40, 0.05, 15]],
"cluster"           : [{"center_type": ["Na", "Cl"], "rcut": 4.0, "min_neighbors": 4}],
"OP"                : [{"type": "lq4", "center_type": ["Na", "Cl"], "neighbor_type": ["Na", "Cl"], "rcut": 4.0}],
"crystal"           : {"classifier": "svm", "weights": [1.0], "intercept": -0.35, "rcut": 3.5},
"temperature"       : 298.0,
"number of moves"   : 5000,
"display frequency" : 100,
"dump frequency"    : 100,
"moves"             : [{"name": "verlet", "weight": 10, "trajectory length": 100},
                       {"name": "replica exchange", "frequency": 10}]
}
```

| Key | Meaning |
|---|---|
| `sim_type` | `"sequential"` or `"parallel"` (see below) |
| `md input prefix` | Simulation `N` reads the MD-MTK input file `<prefix>.N.json` |
| `umbrella sampling` | One member per simulation: `[kn, n0, km, m0]` |
| `cluster` | Definition of a cluster |
| `OP` | Order parameters computed for the atoms of the largest cluster |
| `crystal` | Classifier that marks atoms as crystal-like, and the crystal cutoff |
| `temperature` | Temperature in K, used for the velocities and the Metropolis test |
| `number of moves` | Moves per simulation |
| `display frequency` | A line is written to the log every this many moves |
| `dump frequency` | A frame is written to the dump every this many moves; 0 for none |
| `moves` | The Monte Carlo moves |

Atom types are given by their names in the force-field file. Lengths are in Å. Every
`rcut` must be no larger than the pair cutoff of the MD engine.

### Bias

For simulation `N`, member `N` of `"umbrella sampling"` gives the bias, in units of kT:

```
kn (cluster size - n0)^2 + km (crystal size - m0)^2
```

### Cluster

An atom of the types `center_type` is a candidate if it has at least `min_neighbors`
neighbours of those types within `rcut`. Candidates within `rcut` of each other are
connected, and the largest connected set is the cluster.

### Order parameters

Each entry of `"OP"` has a `type`, the atom types of the central atoms and of the
neighbours, and a cutoff.

| `type` | Order parameter |
|---|---|
| `ql` | Steinhardt q_l |
| `wl` | Steinhardt w_l (even l only) |
| `ql_avg`, `wl_avg` | q_l and w_l of q_lm averaged over the atom and its neighbours (Lechner and Dellago) |
| `lql` | Average over the neighbours of the real part of q̂_l(i)·q̂_l(j)* |
| `c_no` | Coordination number |

Write the value of l in place of `l`, from 2 to 16: `q6`, `lq4`, `w6`, `q6_avg`. The
definitions are in the header of `src/steinhardt.f90`.

### Crystal

The classifier decides, from the order parameters of an atom, whether it is
crystal-like. Crystal-like atoms of the cluster within `rcut` of each other are
connected, and the largest connected set is the crystal.

The only classifier at present is `"svm"`, a linear support vector machine. An atom
with order parameters x is crystal-like if

```
intercept + sum_k weights(k) (x(k) - mean(k)) / scale(k)  >  0
```

`weights` has one number per order parameter, in the order of `"OP"`. `mean` and
`scale` are optional and default to 0 and 1.

### Moves

| `name` | Keys | What it does |
|---|---|---|
| `verlet` | `weight`, `trajectory length` | An MD trajectory of that many timesteps |
| `replica exchange` | `frequency` | Every `frequency` moves, exchanges configurations with a neighbouring simulation (parallel mode) |

A move with a `weight` is chosen at random with probability proportional to its weight.
A move with a `frequency` is made by all simulations together at fixed intervals.

## Sequential and parallel runs

**Sequential.** The simulations run one after the other on all ranks. Only
`<prefix>.1.json` is read: the first simulation starts from the configuration it names,
and each later one starts where the previous one ended. At the end of simulation `N`
the configuration is written with `N.` inserted before `.json` in that name
(`config.json` gives `config.1.json`, `config.2.json`, ...).

**Parallel.** The simulations run side by side, each on its own share of the ranks and
from its own `<prefix>.N.json`, which names its starting configuration. All these files
must exist and must name the same force-field file and cutoff distance; otherwise the
program says what is wrong and ends before starting. Final configurations are written
to `config_final.N.json`.

The configurations a sequential run leaves behind can serve as the starting
configurations of a parallel run.

## Output

One set of files per simulation `N`, written in the folder of the run:

| File | Contents |
|---|---|
| `SimulationLog.N` | Move number, cluster size, crystal size, bias, and the fraction of accepted moves of the first move type |
| `cls_data.N` | Unformatted: cluster size, crystal size (integers) and bias (single-precision real), one record per move made, replica exchanges included |
| `dump.N.xyz` | Configurations in xyz format |
| `config.N.json` or `config_final.N.json` | Final configuration |
| `config_trace` | With replica exchange: the simulation in which each starting configuration is, after every exchange |

The MD engine also writes its own log, `sim.<name>.log`, named after the configuration
file.

## Examples

`examples/nacl` holds NaCl in SPC/E water: 20 Na, 20 Cl and 2,000 waters, 6,040 atoms.

| Folder | Run |
|---|---|
| `sequential/` | Two bias windows, one after the other |
| `parallel/` | The same two windows side by side, with replica exchange every 10 moves |

`make_config.py` turns a configuration file with flexible water into one with rigid
water.

## Layout

| Folder | Contents |
|---|---|
| `src/` | Fortran sources |
| `build/` | `Makefile`; after a build, the object and module files |
| `bin/` | `simulate` (generated) |
| `examples/` | Example runs |
| `old_codes/` | Modules of the earlier design, kept for reference; not built |

## Extending

Each kind of extension is an abstract type with concrete types in their own modules,
allocated by name in a reader. A new source file also needs its object and a dependency
line in `build/Makefile`.

| To add | Extend | Register the name in |
|---|---|---|
| A move | `base_move` in `src/montecarlo.f90` | `read_moves` in `src/montecarlo_read.f90` |
| An order parameter | `base_op` in `src/order_parameter.f90` | `read_ops` in `src/order_parameter_read.f90` |
| A classifier | `base_classifier` in `src/classifier.f90` | `read_classifier` in `src/classifier_read.f90` |
