# HMC-MTK

Hybrid Monte Carlo with umbrella sampling for nucleation studies, written in Fortran.
The molecular dynamics is done by the MD-MTK library; this program supplies the Monte
Carlo moves, the order parameters, the collective variables and the bias.

Each Monte Carlo move is a short constant-energy MD trajectory from fresh
Maxwell-Boltzmann velocities, accepted or rejected with the Metropolis test. The bias
acts on two sizes that are computed after every move:

- the **cluster size**: the number of atoms in the largest cluster,
- the **crystal size**: the number of atoms in the largest crystal inside that cluster.

Further collective variables, such as the radius of the cluster, can be listed in the
input file; they are written with the two sizes and can be given a bias of their own.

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
"temperature"       : 298.0,
"number of moves"   : 5000,
"moves"             : [{"name": "verlet", "weight": 10, "trajectory length": 100},
                       {"name": "replica exchange", "frequency": 10}],
"display frequency" : 100,
"dump frequency"    : 100,
"cluster"           : [{"center_type": ["Na", "Cl"], "rcut": 4.0, "min_neighbors": 4}],
"OP"                : [{"type": "lq4", "center_type": ["Na", "Cl"], "neighbor_type": ["Na", "Cl"], "rcut": 4.0}],
"crystal"           : {"classifier": "svm", "weights": [1.0], "intercept": -0.35, "rcut": 3.5},
"CV"                : [{"name": "cluster radius"},
                       {"name": "crystal radius"},
                       {"name": "min solvent", "solvent_type": ["O"]}],
"umbrella sampling" : [[0.01, 40, 0.05, 10,  0.0, 0.0,  0.0, 0.0,  0.0, 0.0],
                       [0.01, 40, 0.05, 15,  0.0, 0.0,  0.0, 0.0,  0.0, 0.0]]
}
```

| Key | Meaning |
|---|---|
| `sim_type` | `"sequential"` or `"parallel"` (see below) |
| `md input prefix` | Simulation `N` reads the MD-MTK input file `<prefix>.N.json` |
| `temperature` | Temperature in K, used for the velocities and the Metropolis test |
| `number of moves` | Moves per simulation |
| `moves` | The Monte Carlo moves |
| `display frequency` | A line is written to the log every this many moves |
| `dump frequency` | A frame is written to the dump every this many moves; 0 for none |
| `cluster` | Definition of a cluster |
| `OP` | Order parameters computed for the atoms of the largest cluster |
| `crystal` | Classifier that marks atoms as crystal-like, and the crystal cutoff |
| `CV` | Collective variables (optional) |
| `umbrella sampling` | One member per simulation: `[kn, n0, km, m0]`, then optionally a force constant and a target for each collective variable |

The entries may be written in any order; the program reads them in the order shown.
Atom types are given by their names in the force-field file. Lengths are in Å. Every
`rcut` must be no larger than the pair cutoff of the MD engine.

### Moves

| `name` | Keys | What it does |
|---|---|---|
| `verlet` | `weight`, `trajectory length` | An MD trajectory of that many timesteps |
| `replica exchange` | `frequency` | Every `frequency` moves, exchanges configurations with a neighbouring simulation (parallel mode) |

A move with a `weight` is chosen at random with probability proportional to its weight.
A move with a `frequency` is made by all simulations together at fixed intervals.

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
definitions are in the header of `src/op/steinhardt.f90`.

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

### Collective variables

Each entry of `"CV"` has a `name`. The entry is optional.

| `name` | Keys | Value |
|---|---|---|
| `cluster radius` | | Largest distance of an atom of the cluster from the centroid of the cluster |
| `crystal radius` | | Largest distance of an atom of the crystal from the centroid of the crystal; 0 if there is no crystal |
| `min solvent` | `solvent_type` | Smallest distance of an atom of the types `solvent_type` from the centroid of the cluster |

The centroids are unweighted. The collective variables are computed after every move,
written to the log and to `cls_data`, and can be biased (see "Bias"). Which ones are
useful depends on the system studied: see "Extending" to add one.

### Bias

For simulation `N`, member `N` of `"umbrella sampling"` gives the bias, in units of kT:

```
kn (cluster size - n0)^2 + km (crystal size - m0)^2 + sum_i k_i (CV_i - c_i)^2
```

A member holds `kn, n0, km, m0`, followed by one pair `k_i, c_i` (force constant and
target value) for each collective variable, in the order of `"CV"`.

- The pairs are optional and may be given for the first collective variables only. A
  collective variable without a pair has `k_i = 0`: it is computed and written but not
  biased. With three collective variables a member has 4, 6, 8 or 10 numbers.
- All the members must have the same number of numbers. A collective variable that is
  biased in one simulation gets a pair in all of them, with `k_i = 0` where it is not
  biased.

With the three collective variables of the sample above, this biases only the cluster
radius, towards 8 Å in the first simulation and 9 Å in the second:

```json
"umbrella sampling" : [[0.01, 40, 0.05, 10,  0.5, 8.0],
                       [0.01, 40, 0.05, 15,  0.5, 9.0]]
```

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
| `SimulationLog.N` | Move number, cluster size, crystal size, the collective variables, bias, and the fraction of accepted moves of the first move type |
| `cls_data.N` | Unformatted, one record per move made, replica exchanges included: cluster size, crystal size, number of collective variables (integers), then their values and the bias (single-precision reals) |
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

Both inputs list the three collective variables with force constants of zero: they are
written but do not change the sampling.

`make_config.py` turns a configuration file with flexible water into one with rigid
water.

## Layout

| Folder | Contents |
|---|---|
| `src/` | Fortran sources: the framework and the abstract types |
| `src/op/` | The order parameters and their reader |
| `src/classifier/` | The classifiers and their reader |
| `src/cv/` | The collective variables and their reader |
| `build/` | `Makefile`; after a build, the object and module files |
| `bin/` | `simulate` (generated) |
| `examples/` | Example runs |
| `old_codes/` | Modules of the earlier design, kept for reference; not built |

## Extending

Each kind of extension is an abstract type in `src/`, with concrete types in their own
modules, allocated by name in a reader. The concrete order parameters, classifiers and
collective variables are in a folder of their own, together with their reader. A new
source file also needs its object and a dependency line in `build/Makefile`.

A collective variable provides three procedures: `read_params` reads its entries of
the input file, `init` prepares what stays fixed during a run (for example the list of
solvent atoms), and `compute` returns its value from the positions and from the atoms
of the cluster and of the crystal. `src/cv/min_solvent.f90` is a short example.

| To add | Extend | Register the name in |
|---|---|---|
| A move | `base_move` in `src/montecarlo.f90` | `read_moves` in `src/montecarlo_read.f90` |
| An order parameter | `base_op` in `src/order_parameter.f90` | `read_ops` in `src/op/order_parameter_read.f90` |
| A classifier | `base_classifier` in `src/classifier.f90` | `read_classifier` in `src/classifier/classifier_read.f90` |
| A collective variable | `base_cv` in `src/collective_variable.f90` | `read_cvs` in `src/cv/collective_variable_read.f90` |
