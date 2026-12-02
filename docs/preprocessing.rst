Preprocessing Functions
=======================

The 3D preprocessing runs as one chain, on Cartesian and corner-point grids:

.. code-block:: matlab

   [G, fracplanes] = edfmFractureGrid(G, fracplanes, 'Tolerance', tol);
   G               = fracturematrixShaleNNC3D(G, tol);              % shale module
   [G, fracplanes] = edfmFracFracNNC(G, fracplanes, 'Tolerance', tol);
   G               = pedfmProjectionNNC(G);                         % pEDFM only
   G               = computeThermalNNCTransFracMatrix(G, rock, fluid);

``EDFMshalegrid`` and ``fracturefractureShaleNNCs3D`` (shale module) can stand
in for the first and third steps on Cartesian grids.  The thermal functions
must be called **after** the connections are built and **before** the model
is constructed.


edfmFractureGrid
----------------

.. code-block:: matlab

   [G, fracplanes]         = edfmFractureGrid(G, fracplanes)
   [G, fracplanes, report] = edfmFractureGrid(G, fracplanes, 'Tolerance', tol)

Cuts every fracture plate (a convex planar polygon given by ``points``, with
``aperture``, ``perm`` and ``poro``) into one fracture cell per matrix cell it
crosses, on any grid with ``computeGeometry`` geometry, corner-point grids with
faults included.  The plane cuts each face once, along the segment between
the points where it crosses the face's edges; these crossing points are
computed once per grid edge, so neighbouring cells share their cuts and the
pieces tile the plate without gaps, overlaps or T-junctions.  Each cell's cut
polygon is clipped to the plate, and the pieces form a 2D grid extruded to the
aperture, in the same structure as ``EDFMshalegrid``.  On Cartesian grids the
fracture cells and their matrix connections are those of ``EDFMshalegrid``,
except for plates lying on grid faces (see below) and slivers thinner than the
tolerance, which go to the neighbouring cell.  On faults, ``processGRDECL``
places nodes on curved layer lines, so the faces of a cell can miss each other
by a few centimetres; such cracks are closed within each cell.

- A plate lying **on** matrix faces belongs to the cells on the negative side
  of its plane (normal from the order of its vertices); ``pedfmProjectionNNC``
  then links it to the cells on the other side.
- Plates may extend outside the grid or into inactive cells; the part outside
  is dropped, and ``report.coverage`` gives the share kept (a warning,
  ``edfmFractureGrid:partial``, is issued below 99.9%).  A plate that cuts no
  active cell is left out with a warning (``edfmFractureGrid:empty``).
- ``'Tolerance'`` (default 1e-6 times the grid size): distance within which a
  node counts as lying on a plane and two points count as one.
- ``'cells'`` (default all): the matrix cells the plates may cut, as indices
  or a logical mask.  For example, give the reservoir layers of a corner-point
  grid, so that a vertical plate stops at the layers it belongs to even where
  they dip.


edfmFracFracNNC
---------------

.. code-block:: matlab

   [G, fracplanes, report] = edfmFracFracNNC(G, fracplanes, 'Tolerance', tol)

Fracture-fracture connections where plates intersect, with the hfm formula
(Moinfar et al., 2014): two fracture cells whose cuts of the intersection line
overlap over a length :math:`L` are connected by

.. math::

   T = \frac{T_i T_j}{T_i + T_j}, \qquad T_i = \frac{k_i \, w_i \, L}{d_i},

with :math:`w_i` the aperture and :math:`d_i` the mean distance from the line
to the centroids of the parts of cell :math:`i` on either side of it.  It
accepts fracture cells with collinear vertices (next to corner-point faults),
and its result does not depend on node numbering.  The half connectivities
:math:`w_i L / d_i` are kept in ``G.nnc.halfCI``, from which
``pedfmProjectionNNC`` sets the row's CI and weights, so heat and diffusion
use the same formula.


pedfmProjectionNNC
------------------

.. code-block:: matlab

   G           = pedfmProjectionNNC(G)
   [G, report] = pedfmProjectionNNC(G, 'sealed', sealed, 'Tolerance', tol)

Builds the pEDFM connections in the original formulation (see
:doc:`introduction`): one-sided host links, projection links
(type ``'fracpmat'``) to the neighbours whose centroid lies across the plate,
and the list of faces those links replace (``G.nnc.pFaces``,
:math:`\alpha = 1`).  It recomputes every fracture/matrix row with the exact
:math:`\langle d \rangle` of the host cell and stores, per row:

- ``G.nnc.CI``: geometric connectivity index [m]
- ``G.nnc.wt``: weights of the average between the row's two cells
- ``G.nnc.noflow``: links without flow under seal priority
- ``G.nnc.face``: the matrix face a projected link replaces (0 otherwise)

``'sealed'`` (one logical per fracture plane) turns on seal priority for the
flagged fractures; by default it is off.


pedfmFaceMultiplier
-------------------

.. code-block:: matlab

   mult = pedfmFaceMultiplier(G, tol)

Face transmissibility multiplier: ``transmultEDFM``'s area reduction for
fractures lying on faces, times zero on the faces in ``G.nnc.pFaces``.  The
model applies it to flow, heat conduction and molecular diffusion alike.


thermalHFMHarmonicLink and thermalHFMHeatLinks
----------------------------------------------

.. code-block:: matlab

   T          = thermalHFMHarmonicLink(CI, wt, a1, a2)
   [Thr, Thf] = thermalHFMHeatLinks(CI, wt, LR1, LR2, LF1, LF2)

The link of one NNC row,
:math:`T = \CI \,(w_1 + w_2) / (w_1/a_1 + w_2/a_2)`, written so that it stays
finite when a property vanishes and works with automatic differentiation; and
its heat version, which averages the combined (rock + fluid) effective
conductivity and splits the result between the rock and fluid channels.  The
static preprocessing and the dynamic state functions both use them.


computeThermalNNCTransFracMatrix
--------------------------------

.. code-block:: matlab

   G = computeThermalNNCTransFracMatrix(G, rock, fluid)
   G = computeThermalNNCTransFracMatrix(G, rock, fluid, 'TRef', 393.15)

Compute rock and fluid heat NNC transmissibilities for all fracture/matrix
connections.

With ``pedfmProjectionNNC`` (``G.nnc.CI`` and ``G.nnc.wt`` present), each row
conducts with the harmonic mean of the two cells' combined effective
conductivities (``thermalHFMHeatLinks``).  Otherwise (EDFM, 3D) the CI is
back-computed from ``G.nnc.T`` and a harmonic-average formula analogous to
flow is used, with thermal conductivity instead of permeability:

.. math::

   T^{\mathrm{Hr}}_{\mathrm{nnc}} = \CI \cdot
     \frac{s_1 + s_2}
          {s_1 / \tilde{\lambda}_{\mathrm{R},1}
         + s_2 / \tilde{\lambda}_{\mathrm{R},2}}

where :math:`s_i` is the solid volume (cell volume minus pore volume) and
:math:`\tilde{\lambda}_{\mathrm{R},i} = \lambda_{\mathrm{R}} \cdot s_i / V_i`
is the effective rock conductivity.  An analogous formula applies for the
fluid heat transmissibility using pore volume and :math:`\lambda_{\mathrm{F}}`.

**Outputs stored on G:**

- ``G.nnc.transHr``: rock heat NNC transmissibilities
- ``G.nnc.transHf``: fluid heat NNC transmissibilities
- ``G.nnc.CI_dyn``: contact index for the dynamic state functions

**Optional parameters** (name-value pairs):

- ``'pRef'``: reference pressure for ``@(p,T)`` conductivities
  (default ``100*barsa``)
- ``'TRef'``: reference temperature (default ``293.15`` K)


computeThermalNNCTransFracFrac
------------------------------

.. code-block:: matlab

   G = computeThermalNNCTransFracFrac(G, F, fracture, rock, fluid)

Compute rock and fluid heat NNC transmissibilities for fracture/fracture
intersection connections using a star/delta transformation.

This function is only needed for the **2D pipeline**, where fracture/fracture
intersections are handled by ``defineNNCandTrans``.  In the 3D pipeline the
fracture/fracture NNCs are already included in the global NNC list and handled
by ``computeThermalNNCTransFracMatrix``.

**Parameters:**

- ``G``: grid with existing ``G.nnc`` from ``defineNNCandTrans``
- ``F``: fracture grid structure from ``gridFracture2D``
- ``fracture``: fracture definition structure
- ``rock``: with ``rock.lambdaR``
- ``fluid``: with ``fluid.lambdaF``
