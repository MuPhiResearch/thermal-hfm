classdef TestSealPriority < matlab.unittest.TestCase
%TESTSEALPRIORITY  An open fracture sharing cells with a seal must not carry flow across it.
%
%   A seal spans the box at x = 47. Without seal priority, an open fracture 1 m
%   beside it in the same matrix cells carried 76-106% of the unfractured flow
%   across the seal (its projected link jumps the seal). With seal priority none
%   crosses, while an open fracture that physically crosses the seal still
%   connects the two sides through its own grid.

    properties (TestParameter)
        openFracture = struct( ...
            'parallelWestFull',    [46 0.001 46 99.999], ...
            'parallelWestPartial', [46 30 46 70], ...
            'parallelEastFull',    [48 0.001 48 99.999], ...
            'parallelEastPartial', [48 30 48 70]);
    end

    methods (TestClassSetup)
        function setup(~)
            thermalHFMTestUtils.loadModules();
        end
    end

    methods (Test)
        function parallelOpenFractureDoesNotBypassSeal(tc, openFracture)
            % what crosses is the seal's own links (k_f = 1e-12 k_m)
            q = tc.fluxAcross(openFracture);
            tc.verifyLessThan(q, 1e-8);
        end

        function crossingOpenFractureStillConnects(tc)
            q = tc.fluxAcross([30 20 64 80]);
            tc.verifyGreaterThan(q, 0.5, ...
                'An open fracture crossing the seal must still let flow through.');
        end

        function noFlowOnlyOnOtherFracturesThroughSealFaces(tc)
            [~, G] = tc.fluxAcross([46 0.001 46 99.999]);
            proj = G.nnc.face > 0;
            S = G.FracGrid.Frac1;                       % the flagged seal
            ofSeal = G.nnc.cells(:, 2) >= S.cells.start & G.nnc.cells(:, 2) < S.cells.start + S.cells.num;
            tc.verifyTrue(all(G.nnc.noflow == (proj & ~ofSeal & ismember(G.nnc.face, G.nnc.sealFaces))));
            tc.verifyTrue(all(G.nnc.T(G.nnc.noflow) == 0));
            tc.verifyTrue(all(G.nnc.T(proj & ofSeal) > 0), 'the seal keeps its own links');
            tc.verifyTrue(all(ismember(G.nnc.sealFaces, G.nnc.pFaces)));
        end
    end

    methods (Access = private)
        function [q, G] = fluxAcross(~, xy)
            U = thermalHFMTestUtils; km = 100*milli*darcy; e = 1e-3; H = 10;
            pl = @(x0, y0, x1, y1) [x0 y0 e; x1 y1 e; x1 y1 H-e; x0 y0 H-e];
            S = U.plate(pl(47, e, 47, 100-e), 1e-12*km);
            O = U.plate(pl(xy(1), xy(2), xy(3), xy(4)), 1e4*km);
            G = U.buildPEDFM([10 10 1], [100 100 H], [S, O], 'sealed', [true false]);
            Tf = getFaceTransmissibility(G, G.rock) .* pedfmFaceMultiplier(G, 1e-5);
            q = U.steadyFlux(G, Tf, G.nnc.T) / U.steadyFluxUnfractured(G);
        end
    end
end
