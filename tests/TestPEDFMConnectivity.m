classdef TestPEDFMConnectivity < matlab.unittest.TestCase
%TESTPEDFMCONNECTIVITY  Limits the pEDFM connections must honour.
%
%   A fracture spanning the whole cross-section of a box, with the matrix's
%   porosity and thermal conductivity:
%     - sealed (k_f = 1e-12 k_m): no flow crosses it;
%     - transparent (k_f = k_m): the flow equals the unfractured box's;
%     - sealed, for heat: it conducts like the rock it replaces.
%   Measured on release (tolerances leave margin): sealed ~1e-10 (the seal's
%   own links), transparent within 1.6%, conduction within 0.9% for a seal and
%   within 4% for a pure-water open fracture. thermal-hfm 1.0.1 conducted 9-44%
%   across a seal.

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
            % k_f = 1e-12 k_m: what crosses is the seal's own links (~1e-10)
            G = tc.build(geometry, layers, 1e-12);
            q = tc.flux(G);
            tc.verifyLessThan(q, 1e-8, 'A spanning seal must stop the flow.');
        end

        function noCliffNearMatrixPermeability(tc)
            % flow varies continuously with k_f; flagging a lone fracture as
            % a seal changes nothing (seal priority only cuts OTHER fractures)
            q = zeros(4, 2); r = [0.01 0.1 0.5 0.99];
            for i = 1:4
                for flag = [false true]
                    G = tc.build([1 -0.5 0], 1, r(i), flag);
                    q(i, flag + 1) = tc.flux(G);
                end
            end
            tc.verifyEqual(q(:, 2), q(:, 1), 'RelTol', 1e-12);
            tc.verifyTrue(all(diff(q(:, 1)) > 0), 'flux must rise with k_f');
            tc.verifyEqual(q(end, 1), 1, 'AbsTol', 0.03);
        end

        function originalFormulationByDefault(tc)
            G = tc.build([1 -0.5 0], 1, 1e-12);
            tc.verifyEmpty(G.nnc.sealFaces);
            tc.verifyFalse(any(G.nnc.noflow));
        end

        function openFractureConductsHeat(tc)
            % combined-conductivity links: a pure-water fracture (phi = 1)
            % conducts nearly like the rock (0.785 with separate channels)
            U = thermalHFMTestUtils; L = [100 50 10];
            P = U.boxSection([1 -0.5 0], L/2 + [0.3 0.2 0.1], L, 1e-3);
            for phi = [0.5 1]
                G = U.buildPEDFM([20 10 1], L, U.plate(P, 1e4*100*milli*darcy, 'poro', phi));
                [Tf, Tn] = U.heatTransmissibility(G, 2.0, 0.6);
                h = U.steadyFlux(G, Tf, Tn) / U.conductionUnfractured(G, 2.0, 0.6);
                tc.verifyGreaterThan(h, 0.95, sprintf('phi = %.1f', phi));
                tc.verifyLessThan(h, 1.02, sprintf('phi = %.1f', phi));
            end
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
                    tc.verifyLessThan(q, 1e-8);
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
        function G = build(tc, n, nz, kfRel, sealed)
            if nargin < 5, sealed = []; end
            tc.assumeFalse(nz == 1 && abs(n(3)) > 0, 'A dipping plane needs several layers.');
            U = thermalHFMTestUtils;
            dims = [20 10 nz]; if nz > 1, dims = [10 5 nz]; end
            L = [100 50 10 * nz];
            P = U.boxSection(n, L/2 + [0.3 0.2 0.1], L, 1e-3);
            G = U.buildPEDFM(dims, L, U.plate(P, kfRel * 100*milli*darcy), 'sealed', sealed);
        end

        function q = flux(~, G)
            U = thermalHFMTestUtils;
            Tf = getFaceTransmissibility(G, G.rock) .* pedfmFaceMultiplier(G, 1e-5);
            q = U.steadyFlux(G, Tf, G.nnc.T) / U.steadyFluxUnfractured(G);
        end
    end
end
