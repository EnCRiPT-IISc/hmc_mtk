# MCG order parameter: extension to molecular guests

The `mcg` order parameter (`src/op/mcg.f90`, described in `README.md`) takes a guest
as a single site: the atom of the types `center_type`. This suits united-atom methane.

## Planned extension

For guests of several atoms, such as ethane or CO2, the position of a guest is to be
its centre of mass. This is not implemented.

What it will need:

- **Positions instead of neighbour lists.** `mtk%neighbors` lists atoms, so it cannot
  give the guests within `rcut` of a centre of mass or the waters within `water_rcut`
  of it. The centres of mass have to be computed from `mtk%positions` and the molecule
  of every atom from `mtk%molecules`, and the two lists built in the driver.
- **Masses.** The driver has no access to the atom masses at present: either the
  library gives them, or an unweighted centroid is used.
- **Which atoms carry the value and the flags.** The order parameters, `cluster_flag`
  and `crystal_flag` are indexed by atom ID. One atom of each guest (the one of lowest
  ID, as in the `npt` move) can stand for the molecule.
- **The cluster.** The cluster of guests (`src/cluster.f90`) is found from atom
  distances too; it needs the same centres of mass to be consistent with `mcg`.
- **Collective calls.** `mtk%positions` is a collective call like `mtk%neighbors`:
  it must be made on all ranks, before any early return.
