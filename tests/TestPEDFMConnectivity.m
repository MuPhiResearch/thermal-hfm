classdef TestPEDFMConnectivity < matlab.unittest.TestCase
%TESTPEDFMCONNECTIVITY  Limits the pEDFM connections must honour.
%
%   A fracture spanning the whole cross-section of a box, with the matrix's
%   porosity and thermal conductivity:
%     - sealed (k_f = 1e-12 k_m): no flow crosses it;
%     - transparent (k_f = k_m): the flow equals the unfractured box's;
%     - sealed, for heat: it conducts like the rock it replaces.
%   Measured on release (tolerances leave margin): sealed <= 2e-13, transparent
%   within 1.6%, conduction within 0.9%. thermal-hfm 1.0.1 conducted 9-44%.

    properties (TestParameter)
        geometry = struct('xNormal', [1 0 0], 'planOblique', [1 -0.5 0], 'dipping', [1 -0.5 0.4]);
        layers   = struct('one', 1, 'three', 3);
    end

    methods (TestClassSetup)
        function setup(~)
            thermalHFMTestUtils.loadModules();
        end
    end

    methods (Test)
        function sealedFractureBlocksFlow(tc, geometry, layers)
            G = tc.build(geometry, layers, 1e-12);
            q = tc.flux(G);
            tc.verifyLessThan(q, 1e-10, 'A spanning seal must stop the flow.');
        end

        function transparentFractureIsInvisible(tc, geometry, layers)
            G = tc.build(geometry, layers, 1);
            q = tc.flux(G);
            tc.verifyEqual(q, 1, 'AbsTol', 0.03, ...
                'A fracture with the matrix permeability must not change the flow.');
        end

        function plateThroughCellCentroids(tc)
            % A plate through the cell centroids (x = 35 on 10 m cells) must
            % close ONE face per host cell, not both: closing both cut a 10 m
            % slab of matrix out of the flow and stalled the brine example.
            U = thermalHFMTestUtils; L = [100 50 10]; e = 1e-3;
            P = [35 e e; 35 L(2)-e e; 35 L(2)-e L(3)-e; 35 e L(3)-e];
            for kfRel = [1e-12 1]
                G = U.buildPEDFM([10 5 1], L, U.plate(P, kfRel * 100*milli*darcy));
                hosts = unique(G.nnc.cells(strcmp(G.nnc.type, 'fracmat interior'), 1));
                tc.verifyNumElements(G.nnc.pFaces, numel(hosts));
                q = tc.flux(G);
                if kfRel < 1
                    tc.verifyLessThan(q, 1e-10);
                else
                    tc.verifyEqual(q, 1, 'AbsTol', 0.03);
                end
            end
        end

        function sealedFractureConductsHeat(tc, geometry, layers)
            G = tc.build(geometry, layers, 1e-12);
            U = thermalHFMTestUtils;
            [Tf, Tn] = U.heatTransmissibility(G, 2.0, 0.6);
            h = U.steadyFlux(G, Tf, Tn) / U.conductionUnfractured(G, 2.0, 0.6);
            tc.verifyEqual(h, 1, 'AbsTol', 0.02, ...
                'A seal with rock-like conductivity must conduct like the rock.');
        end
    end

    methods (Access = private)
        function G = build(tc, n, nz, kfRel)
            tc.assumeFalse(nz == 1 && abs(n(3)) > 0, 'A dipping plane needs several layers.');
            U = thermalHFMTestUtils;
            dims = [20 10 nz]; if nz > 1, dims = [10 5 nz]; end
            L = [100 50 10 * nz];
            P = U.boxSection(n, L/2 + [0.3 0.2 0.1], L, 1e-3);
            G = U.buildPEDFM(dims, L, U.plate(P, kfRel * 100*milli*darcy));
        end

        function q = flux(~, G)
            U = thermalHFMTestUtils;
            Tf = getFaceTransmissibility(G, G.rock) .* pedfmFaceMultiplier(G, 1e-5);
            q = U.steadyFlux(G, Tf, G.nnc.T) / U.steadyFluxUnfractured(G);
        end
    end
end
