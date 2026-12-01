classdef TestPEDFMNNCInvariants < matlab.unittest.TestCase
%TESTPEDFMNNCINVARIANTS  Structure and formulas of the pedfmProjectionNNC connections.
%
%   Fixture: the barrier + conduit of example_edfm_vs_pedfm_3d (two 45-degree
%   fractures 5 m apart, sharing many host cells) on a 10x10x5 box.

    properties
        G
    end

    methods (TestClassSetup)
        function build(tc)
            thermalHFMTestUtils.loadModules();
            U = thermalHFMTestUtils;
            fr = [U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], 1*nano*darcy), ...
                  U.plate([35 25 5; 35 25 45; 85 75 45; 85 75 5], 10000*darcy, 'poro', 0.5)];
            tc.G = U.buildPEDFM([10 10 5], [100 100 50], fr);
        end
    end

    methods (Test)
        function everyFieldIsRowAligned(tc)
            n = size(tc.G.nnc.cells, 1);
            for f = {'T', 'type', 'area', 'CI', 'wt', 'noflow', 'face'}
                tc.verifySize(tc.G.nnc.(f{1}), [n, size(tc.G.nnc.(f{1}), 2)], f{1});
            end
        end

        function transmissibilityFollowsItsRow(tc)
            G = tc.G; k = G.rock.perm(:, 1); c = double(G.nnc.cells);
            T = thermalHFMHarmonicLink(G.nnc.CI, G.nnc.wt, k(c(:, 1)), k(c(:, 2))) .* ~G.nnc.noflow;
            tc.verifyEqual(G.nnc.T(:), T, 'RelTol', 1e-12);
        end

        function hostLinksAreOneSided(tc)
            % Tene et al. (2017, Eq. 10): CI = A / <d>, with <d> of the host cell
            G = tc.G; r = find(strcmp(G.nnc.type, 'fracmat interior'));
            r = r(1:min(40, end));
            for q = r'
                i = G.nnc.cells(q, 1); f = G.nnc.cells(q, 2);
                P = tc.plateOf(f);
                nrm = cross(P(2,:) - P(1,:), P(3,:) - P(1,:)); nrm = nrm / norm(nrm);
                X = G.nodes.coords(gridCellNodes(G.Matrix, i), :);
                d = calcdavg(X, nrm, P(1, :), 1e-9);
                tc.verifyEqual(G.nnc.CI(q), G.nnc.area(q) / d, 'RelTol', 1e-9);
            end
        end

        function projectedAreaIsCosineScaled(tc)
            G = tc.G; r = find(G.nnc.face > 0);
            host = containers.Map('KeyType', 'double', 'ValueType', 'double');
            h = find(strcmp(G.nnc.type, 'fracmat interior'));
            for q = h', host(double(G.nnc.cells(q, 2))) = G.nnc.area(q); end
            for q = r(1:min(60, end))'
                f = double(G.nnc.cells(q, 2)); P = tc.plateOf(f);
                nrm = cross(P(2,:) - P(1,:), P(3,:) - P(1,:)); nrm = nrm / norm(nrm);
                fa = G.nnc.face(q); nf = G.faces.normals(fa, :) / G.faces.areas(fa);
                tc.verifyEqual(G.nnc.area(q), host(f) * abs(dot(nf, nrm)), 'RelTol', 1e-9);
            end
        end

        function oneLinkPerFractureCellAndFace(tc)
            G = tc.G; r = G.nnc.face > 0;
            key = [double(G.nnc.cells(r, 2)), G.nnc.face(r)];
            tc.verifyEqual(size(unique(key, 'rows'), 1), size(key, 1));
            tc.verifyTrue(all(ismember(G.nnc.face(r), G.nnc.pFaces)));
            m = pedfmFaceMultiplier(G, 1e-5);
            tc.verifyTrue(all(m(G.nnc.pFaces) == 0));
        end
    end

    methods (Access = private)
        function P = plateOf(tc, f)
            fn = fieldnames(tc.G.FracGrid);
            for q = 1:numel(fn)
                F = tc.G.FracGrid.(fn{q});
                if f >= F.cells.start && f < F.cells.start + F.cells.num
                    P = F.points; return
                end
            end
            error('fracture cell %d not found', f);
        end
    end
end
