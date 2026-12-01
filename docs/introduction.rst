Introduction
============

Overview
--------

The **thermal-hfm** module simulates geothermal flow and heat transport
(pressure, temperature, and optionally salinity) through fractured reservoirs
in **MRST 2026a**, on Cartesian and corner-point grids.  It supports
single-phase liquid water and H2O + NaCl brine.  It couples two existing MRST modules:

- **geothermal**: the energy-balance equation, thermal rock and fluid
  properties, and the ``GeothermalModel`` base class.
- **hfm / shale**: embedded-fracture grid structures and the
  fracture/matrix Non-Neighbouring Connections (NNCs).

It bridges the two by gridding fractures on general (including corner-point)
grids, building the projection-based (pEDFM) connections, computing the
thermal NNC transmissibilities, providing a single EDFM/pEDFM-aware model
class (``GeothermalHFMModel``), and supplying state functions that handle the
extended connectivity (regular faces plus NNCs) that fractured grids
require.


Embedded discrete fracture model (EDFM)
---------------------------------------

EDFM represents fractures as additional cells appended to the matrix grid.
Each fracture segment intersecting a matrix cell becomes a fracture cell with
its own volume (area × aperture), porosity, and permeability.  Fracture cells
do not share regular grid faces with the matrix.  Instead they communicate
through **Non-Neighbouring Connections (NNCs)**, extra transmissibility entries
that link each fracture cell to the matrix cell that hosts it, and to other
fracture cells at intersections.

The governing geometric quantity is the **Contact Index (CI)**:

.. math::

   \CI = \frac{A_{\mathrm{intersection}}}{d_{\mathrm{avg}}}

where :math:`A_{\mathrm{intersection}}` is the fracture/cell intersection area
and :math:`d_{\mathrm{avg}}` (written :math:`\langle d \rangle` below) is the
volume-averaged normal distance from the matrix cell to the fracture plane.  An NNC flow transmissibility is
:math:`T = \CI \, k`, and the thermal NNC transmissibility uses the effective
rock or fluid conductivity in place of permeability.

EDFM (Lee et al., 2001; Moinfar et al., 2014) is accurate for conductive
fractures, but it has a well-known limitation.  A fracture lying in the
interior of a matrix cell cannot block flow between that cell and its
neighbours, because the matrix/matrix faces stay fully open.  Low-permeability
features such as barriers and sealed faults are therefore effectively
invisible to the flow field.


Projection-based EDFM (pEDFM)
-----------------------------

The projection-based extension (Ţene et al., 2017) removes this limitation.
thermal-hfm builds it in the original formulation (Ţene et al., 2017, Eq. 10),
with the choice of projection faces and the :math:`\alpha = 1` rule of
HosseiniMehr et al. (2022, Sec. 5), in ``pedfmProjectionNNC``:

1. **Host links.**  A fracture cell :math:`f` inside matrix cell :math:`i` is
   connected to :math:`i` over its *one-sided* area,
   :math:`\CI_{if} = A_{if} / \langle d \rangle_{if}`; the far side is carried
   by the projections.
2. **Projection links.**  For every face of :math:`i` whose neighbour
   :math:`j` has its centroid across the fracture plate (the plate crosses the
   segment joining the two centroids), :math:`f` is connected to :math:`j` over
   the projected area, :math:`\CI_{jf} = A_{if} \, |\mathbf{n}_{\mathrm{face}}
   \cdot \mathbf{n}_f| / \langle d \rangle_{jf}`.
3. **Closed faces.**  The matrix/matrix connection through each such face is
   removed (:math:`\alpha = 1`): the fracture replaces it.

Flow uses the harmonic mean of the two cells' permeabilities on every link.
For a conductive fracture the flow that the closed faces no longer carry goes
through the fracture, so pEDFM stays close to EDFM; for a barrier there is no
way through, and the matrix is sealed.

.. note::

   Flow, heat conduction and molecular diffusion share **one connection
   list**: the same closed faces and the same geometric connectivity index on
   every link, with permeability, effective conductivity or diffusivity
   averaged per link (HosseiniMehr et al., 2022).  Heat uses the harmonic mean
   of the *combined* (rock + fluid) effective conductivity (HosseiniMehr et
   al., 2022, Eq. 54).  A flow barrier therefore conducts heat like the rock it
   replaces, as it should physically.

**Seal priority** (optional, beyond the papers).  An open fracture that shares
matrix cells with a sealing one projects straight across the seal; with a
domain-wide seal it carried 76–106% of the unfractured flow in a test.
Fractures flagged with ``pedfmProjectionNNC(G, 'sealed', flags)`` take
priority: on the faces they cross, the projected links of *other* fractures
carry no flow (they still conduct heat).  The flagged fracture keeps its own
links, so a "seal" with permeability close to the matrix's still behaves like
the matrix.  Without flags, the original formulation is used unchanged.


Corner-point grids
------------------

The fracture preprocessing works on any grid with ``computeGeometry``
geometry, including corner-point grids from ``processGRDECL`` with faults
(MRST 2026a's ``EDFMgrid_CornerPoint`` drops every fracture):

- ``edfmFractureGrid`` cuts each fracture plate by the matrix cells.  The
  plane cuts each face once, and crossing points are computed once per grid
  edge, so neighbouring cells share their cuts and the fracture grid tiles the
  plate without gaps, overlaps or T-junctions, also across faults.
- ``edfmFracFracNNC`` connects intersecting fractures with the hfm formula; it
  accepts the fracture cells with collinear vertices that a conforming grid
  needs next to faults.
- :math:`\langle d \rangle` is integrated exactly over each cell's true shape
  (sampling its bounding box, as hfm does, is off by up to 80% on a cell with
  39-degree pillars).


Overall workflow
----------------

A typical simulation involves the following steps.

**1. Grid generation.**  Create the matrix grid (Cartesian, or corner-point
from ``processGRDECL``), define fracture planes (vertices, aperture, porosity,
permeability), and embed them into the global grid.

- 2D: ``processFracture2D`` |rarr| ``CIcalculator2D`` |rarr| ``gridFracture2D``
- 3D: ``edfmFractureGrid`` (any grid; ``EDFMshalegrid`` also works on
  Cartesian grids)

**2. Connections (flow).**  Compute fracture/matrix and fracture/fracture
connections, and for pEDFM the projection.

- 2D: ``defineNNCandTrans``
- 3D: ``fracturematrixShaleNNC3D`` |rarr| ``edfmFracFracNNC``
- pEDFM: then ``pedfmProjectionNNC`` (this is what makes a grid "pEDFM")

**3. Thermal properties.**  Attach thermal conductivities and heat capacities
to rock and fluid with MRST's ``addThermalRockProps`` and
``addThermalFluidProps``.

**4. Thermal NNC computation.**  Run ``computeThermalNNCTransFracMatrix`` (and
``computeThermalNNCTransFracFrac`` for the 2D pipeline) to obtain the rock and
fluid heat NNC transmissibilities and store the CI for dynamic updates.

**5. Model construction.**  Create a ``GeothermalHFMModel``.  Its
``fractureMethod`` property (``'auto'``, ``'edfm'``, or ``'pedfm'``) selects
how the operators are built: EDFM uses ``setupEDFMOperatorsTPFA``; pEDFM uses
the same operators with the faces crossed by fractures closed and the
projected links appended.  ``'auto'`` picks pEDFM when the grid carries
``G.nnc.pFaces`` (that is, ``pedfmProjectionNNC`` was run), and EDFM
otherwise.

**6. Simulation.**  Define wells, schedule, and initial state, then run
``simulateScheduleAD``.

.. |rarr| unicode:: U+2192 .. right arrow


Design notes
------------

1. **One model class.**  EDFM and pEDFM are two configurations of a single
   ``GeothermalHFMModel``, not separate classes.  The choice is a property of
   the *grid*, namely whether ``pedfmProjectionNNC`` has run and left
   ``G.nnc.pFaces``.  It is selected through the ``fractureMethod`` property:
   ``'auto'`` detects it, while ``'edfm'`` and ``'pedfm'`` force a choice
   (``'pedfm'`` raises an error when the projection data is absent).  Grids
   with the shale module's ``pMatFracNNCs3D`` projection are rejected.

2. **One connection list.**  ``pedfmProjectionNNC`` stores, per NNC row, the
   geometric connectivity index (``G.nnc.CI``) and the weights of the average
   between the row's two cells (``G.nnc.wt``).  The static operators and the
   dynamic state functions evaluate the same link
   (``thermalHFMHarmonicLink``), so they agree by construction.

3. **CI back-computation (EDFM, 3D).**  Without ``pedfmProjectionNNC`` the 3D
   pipeline does not store a CI per row; it is back-computed from ``G.nnc.T``
   via the inverse flow-transmissibility relation and stored as
   ``G.nnc.CI_dyn`` for the dynamic state functions.

4. **Consistent property interface.**  Thermal conductivities are supplied
   through ``rock.lambdaR`` and ``fluid.lambdaF`` (the ``addThermalRockProps``
   and ``addThermalFluidProps`` convention).  Scalars, per-cell vectors, and
   ``@(T)`` or ``@(p,T)`` function handles are all accepted; the
   function-handle forms activate the dynamic state functions.


References
----------

- Lee, S.H., Lough, M.F., Jensen, C.L. (2001).  Hierarchical modeling of flow
  in naturally fractured formations with multiple length scales.
  *Water Resources Research*, 37(3), 443-455.
- Moinfar, A., Varavei, A., Sepehrnoori, K., Johns, R.T. (2014).  Development
  of an efficient embedded discrete fracture model for 3D compositional
  reservoir simulation in fractured reservoirs.  *SPE Journal*, 19(2), 289-303.
- Ţene, M., Bosma, S.B.M., Al Kobaisi, M.S., Hajibeygi, H. (2017).
  Projection-based Embedded Discrete Fracture Model (pEDFM).
  *Advances in Water Resources*, 105, 205-216.
- HosseiniMehr, M., Piguave Tomala, J., Vuik, C., Al Kobaisi, M.,
  Hajibeygi, H. (2022).  Projection-based embedded discrete fracture model
  (pEDFM) for flow and heat transfer in real-field geological formations with
  corner-point grids.  *Advances in Water Resources*, 159, 104091.
