<p align="center">
  <img src="docs/_static/logo.jpg" alt="thermal-hfm" width="50%">
</p>

# thermal-hfm

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22094685.svg)](https://doi.org/10.5281/zenodo.22094685)

**[Poster (PDF)](docs/_static/poster.pdf)** Awarded Best Student Poster Prize, InterPore UK Chapter Conference 2026.

Coupled flow and heat transport through fractured reservoirs in the
[MATLAB Reservoir Simulation Toolbox (MRST)](https://www.sintef.no/projectweb/mrst/),
using the Embedded Discrete Fracture Model (EDFM) and its projection-based
extension (pEDFM), on Cartesian and corner-point grids.

`thermal-hfm` is a third-party MRST module. It bridges MRST's `geothermal` and
`hfm`/`shale` modules: `geothermal` supplies the energy balance and thermal
rock and fluid properties, `hfm`/`shale` supply the embedded-fracture grid
structures and the fracture-matrix Non-Neighbouring Connections (NNCs). This
module adds fracture gridding on corner-point grids, the pEDFM connections in
their original formulation, the thermal NNC transmissibilities, a single
EDFM/pEDFM-aware model class, and the state functions that handle the
extended connectivity (regular faces plus NNCs) that fractured grids require.

**New in 1.0.2:** corner-point grids (faults included), pEDFM in the original
formulation of Ţene et al. (2017) with optional seal priority, exact heat
connectivity on every connection, and a test suite. See the
[changelog](CHANGELOG.md); results differ from 1.0.1 for pEDFM.

## Features

- **One model class for both methods.** `GeothermalHFMModel` covers EDFM and
  pEDFM; its `fractureMethod` property (`'auto'`, `'edfm'`, `'pedfm'`) selects
  the operator builder. `'auto'` detects pEDFM from the grid, namely whether
  `pedfmProjectionNNC` left `G.nnc.pFaces`.
- **Corner-point grids.** `edfmFractureGrid` grids fractures on any MRST grid
  with geometry, including faulted corner-point grids from `processGRDECL`,
  as one conforming fracture grid per plate; `edfmFracFracNNC` connects
  intersecting fractures there too. The `'cells'` option of
  `edfmFractureGrid` confines plates to chosen layers. The model's
  `faceMultiplier` option applies fault multipliers or a vertical-to-horizontal
  permeability ratio to the flow across matrix faces.
- **pEDFM in the original formulation.** `pedfmProjectionNNC` builds one-sided
  host links, projection links to the neighbouring cells and closes the faces
  they replace (Ţene et al., 2017; HosseiniMehr et al., 2022), with the
  average distance to the fracture integrated exactly over each cell. Optional
  seal priority stops open fractures from projecting flow across flagged
  seals.
- **One connection list for flow, heat and diffusion.** Every connection
  carries the same geometric connectivity for all three, with permeability,
  combined effective conductivity or diffusivity averaged per connection
  (HosseiniMehr et al., 2022), so a flow barrier still conducts heat as it
  should physically.
- **Thermal NNC transmissibilities.** `computeThermalNNCTransFracMatrix` and
  `computeThermalNNCTransFracFrac` produce the rock and fluid heat NNC
  transmissibilities for the 3D and 2D pipelines.
- **Dynamic (state-dependent) transmissibilities.** Thermal conductivities may
  be given as scalars, per-cell vectors, or `@(T)` / `@(p,T)` function handles;
  the handle forms activate the dynamic state functions.
- **Single-phase water and H2O + NaCl brine**, with the Spivey EOS for
  temperature- and pressure-dependent density and viscosity.
- **2D and 3D pipelines**, including projection-based (pEDFM) connections.

## Requirements

- MRST **2026a** or later
- Required MRST modules: `hfm`, `geothermal`, `compositional`, plus the usual
  `ad-core`, `ad-props`
- `shale` for the 3D chain (`fracturematrixShaleNNC3D`); `deckformat` for the
  Norne example; `dfm` only for the DFM-vs-EDFM comparison example

## Installation

The module belongs in MRST's `solvers/` directory, alongside `hfm` itself.
Either clone it directly:

```bash
git clone https://github.com/MuPhiResearch/thermal-hfm.git /path/to/mrst/solvers/thermal-hfm
```

or, if you keep MRST in git, add it as a submodule:

```bash
git submodule add https://github.com/MuPhiResearch/thermal-hfm.git solvers/thermal-hfm
```

MRST discovers modules under `solvers/` automatically. If yours lives
elsewhere, register it once per session with:

```matlab
mrstPath('register', 'thermal-hfm', '/path/to/thermal-hfm')
```

Then load it like any other module:

```matlab
mrstModule add hfm geothermal thermal-hfm
```

## Quick start

```matlab
mrstModule add hfm geothermal thermal-hfm ad-core ad-props

% 1. matrix grid (Cartesian or corner-point) + fractures, embedded into the
%    global grid
%    2D: processFracture2D -> CIcalculator2D -> gridFracture2D
%    3D: [G, fracplanes] = edfmFractureGrid(G, fracplanes, 'Tolerance', tol);

% 2. connections
%    2D: defineNNCandTrans
%    3D: G = fracturematrixShaleNNC3D(G, tol);
%        [G, fracplanes] = edfmFracFracNNC(G, fracplanes, 'Tolerance', tol);
%    pEDFM additionally: G = pedfmProjectionNNC(G);

% 3. thermal properties (stock geothermal functions)
G.rock = addThermalRockProps(G.rock, 'lambdaR', 2.0, 'rhoR', 2700, 'CpR', 880);
rock   = G.rock;
fluid  = addThermalFluidProps(fluid, 'Cp', 4200, 'lambdaF', 0.6, 'useEOS', true);

% 4. thermal NNC transmissibilities
G = computeThermalNNCTransFracMatrix(G, rock, fluid);

% 5. model ('auto' picks pEDFM when the grid carries the projection data)
model = GeothermalHFMModel(G, rock, fluid, 'fractureMethod', 'auto');

% 6. wells, schedule, initial state, then
[wellSols, states] = simulateScheduleAD(state0, model, schedule);
```

Each step is described in detail in the
[documentation](https://muphiresearch.github.io/thermal-hfm/).

## Examples

Runnable scripts in [`examples/`](examples), each self-contained:

| Script | What it shows |
|---|---|
| `example_2d_thermal_edfm.m` | Two intersecting fractures in 2D; hot-water injection and thermal breakthrough |
| `example_3d_thermal_edfm.m` | Single vertical fracture plane via the 3D `hfm` pipeline |
| `example_dfm_vs_edfm_comparison.m` | Fully resolved DFM (unstructured Delaunay) vs EDFM on the same problem |
| `example_edfm_vs_pedfm_2d.m` | EDFM vs pEDFM in 2D with a barrier and a conduit fracture |
| `example_edfm_vs_pedfm_3d.m` | The same comparison in 3D |
| `example_edfm_brine_eos.m` | H2O + NaCl brine with the Spivey EOS and dynamic fluid conductivity |
| `example_pedfm_brine_eos.m` | The brine case under pEDFM |
| `example_thermal_doublet.m` | 20-year geothermal doublet in a heterogeneous 3D reservoir with two barriers and two conduits |
| `example_pedfm_norne.m` | Doublet in a sector of the Norne field: faulted corner-point grid, fractures crossing faults, seal priority |

## Repository layout

```
models/           GeothermalHFMModel — the EDFM/pEDFM-aware geothermal model
preprocessing/    fracture grids, pEDFM connections, thermal NNC transmissibilities
statefunctions/   dynamic flow, heat and molecular transmissibilities
examples/         runnable example scripts
tests/            matlab.unittest suite (runtests('tests'))
private/          module loader (modload)
docs/             Sphinx documentation source
```

## Documentation

Full documentation, including the governing equations, the EDFM and pEDFM
formulations, and a reference for every function and state function:

**https://muphiresearch.github.io/thermal-hfm/**

## References

- Lee, S.H., Lough, M.F., Jensen, C.L. (2001). Hierarchical modeling of flow in
  naturally fractured formations with multiple length scales. *Water Resources
  Research*, 37(3), 443–455.
- Moinfar, A., Varavei, A., Sepehrnoori, K., Johns, R.T. (2014). Development of
  an efficient embedded discrete fracture model for 3D compositional reservoir
  simulation in fractured reservoirs. *SPE Journal*, 19(2), 289–303.
- Ţene, M., Bosma, S.B.M., Al Kobaisi, M.S., Hajibeygi, H. (2017).
  Projection-based Embedded Discrete Fracture Model (pEDFM). *Advances in Water
  Resources*, 105, 205–216.
- HosseiniMehr, M., Piguave Tomala, J., Vuik, C., Al Kobaisi, M., Hajibeygi, H.
  (2022). Projection-based embedded discrete fracture model (pEDFM) for flow
  and heat transfer in real-field geological formations with corner-point
  grids. *Advances in Water Resources*, 159, 104091.

## Citation

If you use thermal-hfm in your work, please cite it via its DOI:

> Najafi-Silab, R., Egya, D., Doster, F., Menke, H., & Maes, J. (2026).
> *thermal-hfm: coupled flow and heat transport through embedded discrete
> fractures in MRST*. Zenodo.
> https://doi.org/10.5281/zenodo.22094685

That DOI always resolves to the newest release; each individual release also
receives its own version DOI, listed on the Zenodo record.
Machine-readable metadata is in [CITATION.cff](CITATION.cff), which GitHub
exposes through the "Cite this repository" button.

## License

GPL-3.0, matching MRST. See [LICENSE](LICENSE).
