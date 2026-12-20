# Open design questions

## Starting configuration of each simulation

**Status:** provisional, to be decided.

The entry `"simulations"` of `input.json` used to hold, for each simulation, the bias
parameters and an optional `"config file"`. It is now replaced by `"umbrella sampling"`,
an array with one member per simulation, each member an array of four numbers
`kn, n0, km, m0`. That leaves no place for the configuration file of a simulation.

As a stopgap there is an optional top-level entry with one file name per simulation:

```json
"umbrella sampling" : [[0.01, 40, 0.05, 10],
                       [0.01, 40, 0.05, 15]],
"config files"      : ["config.1.json", "config.2.json"]
```

- With `"config files"`, the program writes `md.<SimNo>.json`, a copy of `md.json` with
  its `"Config file"` replaced by member `SimNo`, and starts the md engine from it.
- Without it, every simulation starts from the configuration named in `md.json`.
- In a sequential run only the first member is used: the md engine is initialized once,
  and each simulation starts where the previous one ended.

The name and the form of this entry were not part of the design; they were chosen only
to keep the parallel example (`nacl/parallel`) running.

**To decide:** where the configuration file of a simulation is given, and under which
key.

**Code:** `SetMDInput` in `input.f90`, called from `main.f90`.
