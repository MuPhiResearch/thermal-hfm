# Changelog

## 1.0.2

pEDFM results change in this release: the projection now follows the original
formulation, and several defects of 1.0.1 are fixed. EDFM connections on
Cartesian grids are those of the shale chain, with the exceptions listed under
`edfmFractureGrid` and `edfmFracFracNNC` below.

### Corner-point grids

- **`edfmFractureGrid`** (new) grids fractures on any MRST grid with
  `computeGeometry` geometry, including faulted corner-point grids from
  `processGRDECL`. MRST 2026a's `EDFMgrid_CornerPoint` drops every fracture.
  The plane cuts each face once and crossing points are computed once per grid
  edge, so each plate becomes one conforming fracture grid without gaps,
  overlaps or T-junctions, also across faults. Plates may extend outside the
  grid; `report.coverage` says how much was kept, and a plate that cuts no
  active cell is left out with a warning. Option `'cells'` confines the plates
  to chosen matrix cells (e.g. the reservoir layers of a dipping grid). Faces of faulted
  corner-point cells can miss each other by a few centimetres: on faults,
  `processGRDECL` places nodes on curved layer lines. Such cracks are closed
  within each cell.
- On Cartesian grids `edfmFractureGrid` gives `EDFMshalegrid`'s fracture cells
  and fracture-matrix connections (same cells, order and areas to 1e-13), with
  two exceptions:
  - A plate lying on grid faces belongs to the cells on one side, linked to the
    other side by the projection, instead of having two boundary rows.
  - A sliver thinner than the tolerance goes to the neighbouring cell.
  On a 154-fracture case the two chains give the same injector-producer
  conductance to four digits, for EDFM and pEDFM. Gridding is 13 times faster
  and the fracture-fracture connections 15 times faster.
- **`edfmFracFracNNC`** (new) replaces `fracturefractureShaleNNCs3D`, with the
  same hfm formula. The stock routine fails on fracture cells with collinear
  vertices, which a conforming grid needs next to faults. On cells with more
  than four vertices, its result also depends on node numbering, by up to 9%.
  The fixed hfm geometry (MRST pull request 38) agrees with `edfmFracFracNNC`
  to 1e-13.
- The average distance from a cell to a fracture, ⟨d⟩, is integrated exactly
  over the cell's true shape. Sampling the bounding box, as hfm does, is off
  by up to 80% on a cell with 39-degree pillars.
- **`example_pedfm_norne.m`** (new): a doublet in a sector of the Norne field.
  It has fractures crossing faults and a sealing barrier with seal priority.

### pEDFM in the original formulation

- **`pedfmProjectionNNC`** (new) replaces the shale module's `pMatFracNNCs3D`.
  It builds the connections of Ţene et al. (2017, Eq. 10), with the projection
  faces and the α = 1 rule of HosseiniMehr et al. (2022):
  - one-sided host links;
  - projection links to every neighbour whose centroid lies across the plate;
  - the faces those links replace are closed.

  Grids carrying `pMatFracNNCs3D` connections are rejected with an error.
- Fixed: `pMatFracNNCs3D` appended its transmissibilities before removing
  duplicate rows, so `G.nnc.T` was misaligned with `G.nnc.cells`, even with a
  single fracture.
- Fixed: heat on projected rows used a connectivity back-computed from the
  flow transmissibility, so a sealing barrier conducted only 9–44% of the heat
  it should. Every row now stores its geometric connectivity (`G.nnc.CI`) and
  averaging weights (`G.nnc.wt`). Flow, heat and diffusion use the same links
  (`thermalHFMHarmonicLink`), in the static operators and the dynamic state
  functions alike.
- Heat uses the harmonic mean of the combined rock + fluid effective
  conductivity (HosseiniMehr et al., 2022, Eq. 54), split between the two
  channels (`thermalHFMHeatLinks`). An open fracture with porosity 1 now
  conducts 96% of the rock's heat, up from 79%.
- Fracture-fracture rows from `edfmFracFracNNC` keep their two half
  connectivities, so heat on them follows the hfm formula exactly.
- **Seal priority** (optional, beyond the papers). Flag fractures with
  `pedfmProjectionNNC(G, 'sealed', flags)`: on the faces a flagged fracture
  crosses, the projected links of other fractures carry no flow. Heat still
  conducts on those links. Without flags, an open fracture sharing cells with
  a seal projects flow straight across it.
- `GeothermalHFMModel`: `'auto'` now detects pEDFM by `G.nnc.pFaces`.
  `pedfmFaceMultiplier` replaces `transmultpEDFM`.
- `GeothermalHFMModel` option `'faceMultiplier'` (new): multiplies the flow
  transmissibility of matrix faces, e.g. fault multipliers or kv/kh on the top
  and bottom faces of a corner-point grid (the 3D chain takes one permeability
  per cell). Heat conduction and diffusion are not multiplied.

### Examples, tests, documentation

- The 3D examples use the new chain:
  `edfmFractureGrid` → `fracturematrixShaleNNC3D` → `edfmFracFracNNC` →
  `pedfmProjectionNNC`.
- `example_pedfm_brine_eos.m`: the barrier was moved off rows of cell
  centroids and now leaves a full row of cells open at each end.
- `example_thermal_doublet.m` writes its figures to the temporary folder, no
  longer outside the module.
- Example results, end temperatures, 1.0.1 → 1.0.2:

  | Example | 1.0.1 | 1.0.2 |
  |---|---|---|
  | 2D and 3D comparisons | | unchanged |
  | Brine, pEDFM | 147.7 °C | 147.6 °C |
  | Doublet, pEDFM | 101.1 °C | 101.3 °C |

- `tests/`: a `matlab.unittest` suite (`runtests('tests')`), run by GitHub
  Actions on pushes and pull requests to `main`.
- The documentation describes the 1.0.2 chain and formulation.

### Known limitations

- `fracturematrixShaleNNC3D` (shale module) still computes the EDFM
  connectivity from a bounding-box ⟨d⟩. `pedfmProjectionNNC` recomputes it
  exactly, but EDFM-only runs on sheared cells keep the approximation.
- With α = 1, a gap narrower than half a cell between a fracture's edge and
  another fracture or the boundary is closed. This is a property of the
  original formulation.
- The original formulation averages permeability over ⟨d⟩, not over the
  aperture, so it overstates moderate barriers. In the tests, a spanning
  fracture with k_f = 0.01 k_m passes about 38% of the unfractured flow,
  where a resolved layer of the same aperture would pass nearly all of it.
- Parallel plates of one fracture (`fractureID`) are not connected to each
  other by `edfmFracFracNNC`.
- When a fault crack is closed in one cell but its neighbour has no crack at
  that spot, a centimetre-long fracture-grid edge stays unshared. This
  happened at 2 of about 2,500 open edges in tests on the whole Norne field.

## 1.0.1 and earlier

See the [releases](https://github.com/MuPhiResearch/thermal-hfm/releases).
