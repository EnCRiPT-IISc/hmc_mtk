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
exchange between neighbouring windows. The volume is constant by default; with a volume
move the simulation is at constant pressure.

## Requirements

- The MD-MTK library, installed with `make install` in its folder (by default under
  `~/.local`). It must be a version that has `set_box`, `box_limits` and `molecules`.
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
| `crystal` | Classifier that marks atoms as crystal-like, and how crystal-like atoms are connected (a cutoff, or the pairs of an order parameter) |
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
| `npt` | `weight`, `pressure`, `max volume change` | Changes the volume of the box, for a simulation at constant pressure |

A move with a `weight` is chosen at random with probability proportional to its weight.
A move with a `frequency` is made by all simulations together at fixed intervals.

**Volume move.** Without an `npt` move the volume is constant. With one, the pressure is
`pressure` (in atm), and each move changes the volume by an amount drawn uniformly
between minus and plus `max volume change` (in Å³):

```json
{"name": "npt", "weight": 1, "pressure": 1.0, "max volume change": 300.0}
```

- The box stays cubic. Each molecule is moved as a whole: its first atom (lowest atom
  number) is scaled with the box and the other atoms keep their vectors from it, so bond
  lengths and angles do not change. The molecules are taken from the `"Bonds"` and the
  `"Rigid waters"` of the configuration file; an atom without bonds is moved on its own.
- The move is accepted with the Metropolis test on
  `(ΔU + P ΔV)/kT − N ln(V'/V) + Δbias`, where N is the number of molecules.
- Choose `max volume change` so that roughly half of the moves are accepted; the fraction
  is written at the end of the log. A volume move costs about one force evaluation.
- Add the collective variable `"volume"` to see the volume in the log and in `cls_data`.
- The box length may not move more than 5% from that of the starting configuration,
  because the MD engine sizes its buffers and its Ewald mesh for that box (see its
  README). A volume move that would leave this range is not made: the run ends there in
  good order, the log says why, and the final configuration is written as usual.
  Restart from it; its box becomes the new reference. In a sequential run the later
  simulations are not run. In a parallel run without replica exchange the other
  simulations go on to their end. With replica exchange all simulations end together,
  at the next move at which an exchange is due; until then the simulation that reached
  the limit keeps its configuration and makes no moves.
- A replica exchange is rejected if the box of one configuration is outside the range
  of the other simulation.
- The MD engine has no long-range correction for the Lennard-Jones energy, so the
  density is that of the potential truncated at the cutoff.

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
| `mcg` | Number of mutually coordinated partners of a guest, for gas hydrates |

Write the value of l in place of `l`, from 2 to 16: `q6`, `lq4`, `w6`, `q6_avg`. The
definitions are in the header of `src/op/steinhardt.f90`.

#### Mutually coordinated guests

`mcg` is the order parameter of Barnes et al., J. Chem. Phys. 140, 164506 (2014), for
the nucleation of gas hydrates. Its entry names the guests and the water oxygens:

```json
"cluster" : [{"center_type": ["M"], "rcut": 9.0, "min_neighbors": 0}],
"OP"      : [{"type": "mcg", "center_type": ["M"], "water_type": ["mW"]}],
"crystal" : {"classifier": "svm", "weights": [1.0], "intercept": -2.5, "connectivity": "op"},
```

Two guests are a mutually coordinated pair if they are within `rcut` of each other and
share at least `min_shared_waters` waters. A water is shared if it is within
`water_rcut` of both guests and, seen from each guest, within `angle` degrees of the
line to the other guest.

| Key | Default | Meaning |
|---|---|---|
| `center_type` | compulsory | Atom types of the guests (one site per guest) |
| `water_type` | compulsory | Atom types of the waters (the oxygens) |
| `rcut` | 9.0 | Largest distance of the two guests of a pair (A) |
| `water_rcut` | 6.0 | Largest distance of a shared water from each guest (A) |
| `angle` | 45.0 | Opening angle of the cone at each guest (degrees) |
| `min_shared_waters` | 5 | Smallest number of shared waters of a pair |

The value of a guest of the cluster is the number of its partners, whether these are
in the cluster or not. With the classifier `"svm"`, one weight of 1 and an intercept
of -0.5 mark the guests with at least one partner (MCG-1), and an intercept of -2.5
those with at least three (MCG-3). With `"connectivity": "op"` the crystal size is
then the MCG-1 or MCG-3 size: see "Crystal".

- The pair cutoff of the MD engine must be at least `rcut`, and the box longer than
  `rcut` + 2 `water_rcut`.
- In a perfect structure I hydrate a guest of a small cage has 12 partners and one of
  a large cage 14. Two of the six waters of a hexagonal face are at exactly 45 degrees
  there, so the count of the ideal lattice depends on rounding; it does not in a
  thermal configuration.

### Crystal

The classifier decides, from the order parameters of an atom, whether it is
crystal-like. Crystal-like atoms of the cluster that are connected belong to the same
crystal, and the largest connected set is the crystal. The optional key
`"connectivity"` says which atoms are connected:

| `"connectivity"` | Connected atoms |
|---|---|
| `"distance"` (default) | Crystal-like atoms within `rcut` of each other; `rcut` is compulsory |
| `"op"` | The pairs found by an order parameter, at present the mutually coordinated pairs of `mcg`, of which both atoms are in the cluster; `rcut` is not read. `"OP"` must hold exactly one such order parameter |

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
| `volume` | | Volume of the box in Å³ |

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
| `SimulationLog.N` | Move number, cluster size, crystal size, the collective variables, bias, and the fraction of accepted moves of the first move type. The last lines, which start with `#`, give the number of moves of each type and the fraction accepted |
| `cls_data.N` | Unformatted, one record per move made, replica exchanges included: cluster size, crystal size, number of collective variables (integers), then their values and the bias (single-precision reals) |
| `dump.N.xyz` | Configurations in xyz format; the comment line of each frame holds the box length |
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

`examples/mW_methane` holds 100 united-atom methanes in 1,900 mW waters (2,000 atoms),
taken from the example of the same name of the MD-MTK library. It is a sequential run
of two bias windows on the MCG-1 size: the cluster is the largest set of methanes
within 9 A of each other, the order parameter is `mcg`, and the crystal is connected
through the mutually coordinated pairs. The pair cutoff in `md.1.json` is 9 A, as `mcg`
needs; an intercept of -2.5 in `"crystal"` gives the MCG-3 size instead.

```bash
cd examples/mW_methane
mpirun -np 4 ../../bin/simulate input.json
```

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

An order parameter provides `read_params`, `compute` and `get_values`. One that also
finds pairs of connected atoms, as `mcg` does, sets `provides_pairs` and overrides
`get_pairs`; the crystal can then be connected through these pairs.

| To add | Extend | Register the name in |
|---|---|---|
| A move | `base_move` in `src/montecarlo.f90` (`src/npt.f90` is a short example) | `read_moves` in `src/montecarlo_read.f90` |
| An order parameter | `base_op` in `src/order_parameter.f90` | `read_ops` in `src/op/order_parameter_read.f90` |
| A classifier | `base_classifier` in `src/classifier.f90` | `read_classifier` in `src/classifier/classifier_read.f90` |
| A collective variable | `base_cv` in `src/collective_variable.f90` | `read_cvs` in `src/cv/collective_variable_read.f90` |
