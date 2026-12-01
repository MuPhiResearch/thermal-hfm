Dynamic State Functions
=======================

When thermal conductivity or permeability is provided as a function handle
(e.g., ``@(p,T)``), the transmissibilities must be recomputed at every Newton
iteration.  The standard MRST ``DynamicTransmissibility`` state function
produces vectors of length ``G.faces.num``, but EDFM operators expect
``G.faces.num + nNNC``.  The classes below fix this size mismatch.


EDFMDynamicHeatTransmissibility
-------------------------------

Dynamic heat transmissibility for EDFM/pEDFM grids.

Activated automatically by ``GeothermalHFMModel.setupStateFunctionGroupings``
when ``rock.lambdaR`` is a ``@(T)`` function handle or ``fluid.lambdaF``
is a ``@(p,T)`` function handle.

**Constructor:**

.. code-block:: matlab

   prop = EDFMDynamicHeatTransmissibility(model, 'hf');  % fluid
   prop = EDFMDynamicHeatTransmissibility(model, 'hr');  % rock

**Evaluation** (called each Newton iteration):

1. **Face part** (size ``G.faces.num``): per-cell effective conductivity
   is converted to face transmissibilities via harmonic averaging of
   two-point half-transmissibilities.
2. **NNC part** (size ``nNNC``): with pEDFM, the per-row link of
   ``pedfmProjectionNNC`` (``G.nnc.CI``, ``G.nnc.wt``) on the combined rock +
   fluid conductivity (``thermalHFMHeatLinks``); otherwise the stored
   ``G.nnc.CI_dyn`` with a pore-volume-weighted (fluid) or
   solid-volume-weighted (rock) harmonic average.
3. The two parts are concatenated to produce a vector of length
   ``G.faces.num + nNNC``.

The same face multiplier as flow (``pedfmFaceMultiplier``) is applied to the
face part, and the NNC part uses the same geometric connectivity as flow, so
a flow barrier still conducts heat (seal priority removes flow only).


EDFMDynamicFlowTransmissibility
-------------------------------

Dynamic flow transmissibility for EDFM/pEDFM grids.

Activated when ``rock.perm`` is a ``@(p,T)`` function handle.

Applies ``pedfmFaceMultiplier`` to the face part and, with pEDFM, the
per-row link (``thermalHFMHarmonicLink``) to the NNC part, with no flow on the
links that seal priority closes; this matches the static flow operators.

**Constructor:**

.. code-block:: matlab

   prop = EDFMDynamicFlowTransmissibility(model);


EDFMDynamicMolecularTransmissibility
-------------------------------------

Dynamic molecular (diffusive) transmissibility for EDFM/pEDFM grids.

Produces a cell array of transmissibility vectors (one per component),
each of length ``G.faces.num + nNNC``.

The same face multiplier and per-row link as flow are applied, by analogy
with heat conduction (molecular diffusion is a Laplacian flux through the
pore space).

**Constructor:**

.. code-block:: matlab

   prop = EDFMDynamicMolecularTransmissibility(model);
