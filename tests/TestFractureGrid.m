classdef TestFractureGrid < matlab.unittest.TestCase
%TESTFRACTUREGRID  edfmFractureGrid and edfmFracFracNNC on Cartesian and corner-point grids.
%
%   - On a Cartesian box the fracture cells and their matrix connections are
%     those of the shale module's EDFMshalegrid.
%   - On corner-point grids (tilted pillars, non-planar faces, faults) each
%     plate is covered exactly, by one connected, conforming fracture grid.
%   - Plates are clipped to the grid; a plate on matrix faces belongs to the
%     cells on the negative side of its plane.
%   - Fracture-fracture connections follow the hfm formula, also next to
%     faults (where fracture cells have collinear vertices).
%   - pEDFM on a corner-point grid: a spanning seal stops the flow.

    properties (TestParameter)
        kind = {'tilted', 'twisted', 'faulted'};
    end

    methods (TestClassSetup)
        function setup(~)
            thermalHFMTestUtils.loadModules();
        end
    end

    methods (Test)
        function cartesianMatchesShaleGridder(tc)
            U = thermalHFMTestUtils;
            fr = [U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], 1*darcy), ...
                  U.plate(U.boxSection([0.3 -0.4 0.85], [52 48 23], [100 100 50], 6), 1*darcy)];
            G = computeGeometry(cartGrid([10 10 5], [100 100 50]));
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            [Ga, ~] = EDFMshalegrid(G, fr, 'Tolerance', 1e-3, 'Verbose', false);
            Gb = edfmFractureGrid(G, fr, 'Tolerance', 1e-3);
            for k = 1:numel(fr)
                Fa = Ga.FracGrid.(sprintf('Frac%d', k)); Fb = Gb.FracGrid.(sprintf('Frac%d', k));
                tc.verifyEqual(Fb.matrix_connection.cells, Fa.matrix_connection.cells);
                tc.verifyEqual(Fb.matrix_connection.area, Fa.matrix_connection.area, 'RelTol', 1e-10);
                tc.verifyEqual(Fb.cells.volumes, Fa.cells.volumes, 'RelTol', 1e-10);
            end
        end

        function plateIsCoveredByOneConformingGrid(tc, kind)
            U = thermalHFMTestUtils;
            [G, plates] = tc.cornerPointCase(kind);
            fr = cellfun(@(P) U.plate(P, 1*darcy, 'aperture', 0.04), plates);
            [Gf, ~, rep] = edfmFractureGrid(G, fr, 'Tolerance', 1e-3);
            for k = 1:numel(fr)
                F = Gf.FracGrid.(sprintf('Frac%d', k));
                tc.verifyEqual(rep(k).coverage, 1, 'AbsTol', 1e-10);
                tc.verifyEqual(rep(k).components, 1);
                tc.verifyEqual(rep(k).openCuts, 0);
                tc.verifyEqual(sum(F.cells.volumes) / 0.04, tc.area(plates{k}), 'RelTol', 1e-10);
                % conforming: the only open edges are on the plate's outline
                nc = F.cells.num; lat = 2 * nc + 1:F.faces.num;
                open = lat(any(F.faces.neighbors(lat, :) == 0, 2));
                tc.verifyEqual(sum(F.faces.areas(open)) / 0.04, tc.perimeter(plates{k}), 'RelTol', 1e-9);
            end
        end

        function plateOutsideTheGridIsClipped(tc)
            U = thermalHFMTestUtils;
            G = computeGeometry(cartGrid([10 10 5], [100 100 50]));
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            fr = U.plate([-20 30 10; 120 30 10; 120 30 40; -20 30 40], 1*darcy);
            [~, ~, rep] = tc.verifyWarning(@() edfmFractureGrid(G, fr, 'Tolerance', 1e-3), ...
                'edfmFractureGrid:partial');
            tc.verifyEqual(rep.coverage, 100 / 140, 'RelTol', 1e-12);
        end

        function plateOutsideTheGridIsLeftOut(tc)
            U = thermalHFMTestUtils;
            G = computeGeometry(cartGrid([10 10 5], [100 100 50]));
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            fr = [U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], 1*darcy), ...
                  U.plate([150 10 5; 190 10 5; 190 10 45; 150 10 45], 1*darcy), ...
                  U.plate([35 25 5; 35 25 45; 85 75 45; 85 75 5], 1*darcy)];
            [Gf, fp, rep] = tc.verifyWarning(@() edfmFractureGrid(G, fr, 'Tolerance', 1e-3), ...
                'edfmFractureGrid:empty');
            tc.verifyEqual([rep.cells] > 0, [true false true]);
            tc.verifyEqual(fieldnames(Gf.FracGrid), {'Frac1'; 'Frac2'});
            tc.verifyEqual(Gf.FracGrid.Frac2.fracplanenumber, 3);
            tc.verifyEqual([fp.processed], [true false true]);
            tc.verifyEqual(Gf.cells.num, G.cells.num + rep(1).cells + rep(3).cells);
        end

        function plateConfinedToChosenCells(tc)
            % 'cells': a plate through all five layers, allowed only in layers 2-4
            U = thermalHFMTestUtils;
            G = computeGeometry(cartGrid([10 10 5], [100 100 50]));
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            P = [20 15 0; 20 15 50; 75 70 50; 75 70 0];
            z = G.cells.centroids(:, 3); keep = z > 10 & z < 40;
            [Ga, ~, ra] = edfmFractureGrid(G, U.plate(P, 1*darcy), 'Tolerance', 1e-3);
            [Gb, ~, rb] = tc.verifyWarning(@() edfmFractureGrid(G, U.plate(P, 1*darcy), ...
                'Tolerance', 1e-3, 'cells', keep), 'edfmFractureGrid:partial');
            tc.verifyTrue(all(keep(Gb.FracGrid.Frac1.matrix_connection.cells)));
            tc.verifyEqual(rb.area, 0.6 * ra.area, 'RelTol', 1e-10);
            tc.verifyEqual(rb.components, 1);
            hostA = Ga.FracGrid.Frac1.matrix_connection.cells;
            tc.verifyEqual(sort(Gb.FracGrid.Frac1.matrix_connection.cells), sort(hostA(keep(hostA))));
        end

        function plateOnFacesBelongsToNegativeSide(tc)
            % a plate on the layer boundary z = 20 belongs to the layer on the
            % negative side of its normal; the projection reaches the other
            % layer and closes the faces between
            U = thermalHFMTestUtils;
            for sgn = [1 -1]
                P = [12 12 20; 88 12 20; 88 88 20; 12 88 20];
                if sgn < 0, P = flipud(P); end
                G = U.buildPEDFM([10 10 5], [100 100 50], U.plate(P, 1*darcy));
                fm = strcmp(G.nnc.type, 'fracmat interior'); pr = G.nnc.face > 0;
                zc = G.cells.centroids(:, 3);
                tc.verifyEqual(unique(zc(G.nnc.cells(fm, 1))), 20 - sgn * 5);
                tc.verifyEqual(unique(zc(G.nnc.cells(pr, 1))), 20 + sgn * 5);
                tc.verifyEqual(nnz(pr), 64);
                tc.verifyEqual(G.faces.centroids(G.nnc.pFaces, 3), 20 * ones(64, 1), 'AbsTol', 1e-12);
            end
        end

        function fracFracFollowsHfmFormula(tc)
            % two vertical plates crossing at x = 45, y = 55 (cell middles):
            % L = height of the stretch in a layer, d = 2.5 m on either plate
            U = thermalHFMTestUtils;
            kA = 1*darcy; kB = 5*darcy; wA = 0.04; wB = 0.01;
            fr = [U.plate([45 12 2; 45 88 2; 45 88 48; 45 12 48], kA, 'aperture', wA), ...
                  U.plate([12 55 2; 88 55 2; 88 55 48; 12 55 48], kB, 'aperture', wB)];
            G = computeGeometry(cartGrid([10 10 5], [100 100 50]));
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            [G, fp] = edfmFractureGrid(G, fr, 'Tolerance', 1e-3);
            [G, ~, rep] = edfmFracFracNNC(G, fp, 'Tolerance', 1e-3);
            ff = strcmp(G.nnc.type, 'fracfrac');
            tc.verifyEqual(rep.length, 46, 'RelTol', 1e-12);
            tc.verifyEqual(nnz(ff), 5);
            L = sort([8; 10; 10; 10; 8]);
            Ta = kA * wA * L / 2.5; Tb = kB * wB * L / 2.5;
            tc.verifyEqual(sort(G.nnc.T(ff)), Ta .* Tb ./ (Ta + Tb), 'RelTol', 1e-12);
            % the projection keeps these rows and gives them a link that
            % reproduces them, for flow and (with conductivities) for heat
            Gp = pedfmProjectionNNC(G);
            tc.verifyEqual(Gp.nnc.T(ff), G.nnc.T(ff), 'RelTol', 1e-12);
            c = double(Gp.nnc.cells(ff, :)); k = Gp.rock.perm(:, 1);
            tc.verifyEqual(thermalHFMHarmonicLink(Gp.nnc.CI(ff), Gp.nnc.wt(ff, :), k(c(:, 1)), k(c(:, 2))), ...
                Gp.nnc.T(ff), 'RelTol', 1e-12);
        end

        function fracFracAlongFractureCellEdge(tc)
            % the line where a diagonal plate meets a plate on the grid plane
            % y = 60 runs along the edge between two cells of the diagonal
            % plate: both connect (d = a quarter of their width, 7.07 m, as
            % the line is on their edge), the other plate's cell at d = 2.5 m
            U = thermalHFMTestUtils;
            kA = 1*darcy; kB = 5*darcy; wA = 0.04; wB = 0.01;
            fr = [U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], kA, 'aperture', wA), ...
                  U.plate([10 60 5; 90 60 5; 90 60 45; 10 60 45], kB, 'aperture', wB)];
            G = computeGeometry(cartGrid([10 10 5], [100 100 50]));
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            [G, fp] = edfmFractureGrid(G, fr, 'Tolerance', 1e-3);
            [G, ~, rep] = edfmFracFracNNC(G, fp, 'Tolerance', 1e-3);
            ff = strcmp(G.nnc.type, 'fracfrac');
            tc.verifyEqual(rep.length, 40, 'RelTol', 1e-12);       % same height: every part a rectangle
            L = sort([5; 5; 5; 5; 10; 10; 10; 10; 10; 10]);
            Ta = kA * wA * L / (sqrt(50) / 4); Tb = kB * wB * L / 2.5;
            tc.verifyEqual(sort(G.nnc.T(ff)), Ta .* Tb ./ (Ta + Tb), 'RelTol', 1e-12);
        end

        function fracFracOneCellAgainstTwo(tc)
            % one layer: the plate on y = 60 has one cell on the line, the
            % diagonal plate two (the line is on their edge); either order
            U = thermalHFMTestUtils;
            kA = 1*darcy; kB = 5*darcy; wA = 0.04; wB = 0.01;
            fr = [U.plate([10 60 1; 90 60 1; 90 60 9; 10 60 9], kB, 'aperture', wB), ...
                  U.plate([20 15 1; 20 15 9; 75 70 9; 75 70 1], kA, 'aperture', wA)];
            Ta = kB * wB * 8 / 2.5; Tb = kA * wA * 8 / (sqrt(50) / 4);
            for order = {[1 2], [2 1]}
                G = computeGeometry(cartGrid([10 10 1], [100 100 10]));
                G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
                [G, fp] = edfmFractureGrid(G, fr(order{1}), 'Tolerance', 1e-3);
                [G, ~, rep] = edfmFracFracNNC(G, fp, 'Tolerance', 1e-3);
                ff = strcmp(G.nnc.type, 'fracfrac');
                tc.verifyEqual(rep.length, 8, 'RelTol', 1e-12);
                tc.verifyEqual(G.nnc.T(ff), repmat(Ta * Tb / (Ta + Tb), 2, 1), 'RelTol', 1e-12);
                tc.verifyEqual(size(G.nnc.halfCI), [size(G.nnc.cells, 1), 2]);
            end
        end

        function shaleChainStillWorks(tc)
            % EDFMshalegrid + fracturefractureShaleNNCs3D: the projection keeps
            % their fracture-fracture T and every row follows its CI and weights
            U = thermalHFMTestUtils;
            fr = [U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], 1*darcy), ...
                  U.plate(U.boxSection([0.3 -0.4 0.85], [52 48 23], [100 100 50], 6), 1*darcy)];
            G = U.buildPEDFM([10 10 5], [100 100 50], fr, 'projection', false, 'chain', 'shale');
            Gp = pedfmProjectionNNC(G);
            ff = strcmp(G.nnc.type, 'fracfrac');
            tc.verifyGreaterThan(nnz(ff), 0);
            tc.verifyEqual(Gp.nnc.T(ff), G.nnc.T(ff), 'RelTol', 1e-12);
            c = double(Gp.nnc.cells); k = Gp.rock.perm(:, 1);
            tc.verifyEqual(Gp.nnc.T(:), thermalHFMHarmonicLink(Gp.nnc.CI, Gp.nnc.wt, k(c(:, 1)), k(c(:, 2))) ...
                .* ~Gp.nnc.noflow, 'RelTol', 1e-12);
        end

        function fracFracNextToFaults(tc)
            % plates crossing at y = 53, z = 15 on a faulted grid: the stock
            % routine fails on the fracture cells with collinear vertices
            U = thermalHFMTestUtils;
            G = TestFractureGrid.cornerPointFaulted();
            fr = [U.plate([90 53 10; 150 53 10; 150 53 40; 90 53 40], 1*darcy), ...
                  U.plate([60 40 15; 160 40 15; 160 140 15; 60 140 15], 1*darcy)];
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
            [G, fp] = edfmFractureGrid(G, fr, 'Tolerance', 1e-3);
            evalc('G = fracturematrixShaleNNC3D(G, 1e-3);');
            [G, ~, rep] = edfmFracFracNNC(G, fp, 'Tolerance', 1e-3);
            tc.verifyEqual(rep.length, 60, 'RelTol', 1e-9);
            ff = strcmp(G.nnc.type, 'fracfrac');
            tc.verifyGreaterThan(nnz(ff), 5);
            tc.verifyTrue(all(G.nnc.T(ff) > 0 & isfinite(G.nnc.T(ff))));
            G = pedfmProjectionNNC(G);
            tc.verifyTrue(all(isfinite(G.nnc.T)));
        end

        function exactDistanceOnShearedCells(tc)
            % host CI = A / <d>, with <d> over the true (sheared) cell
            U = thermalHFMTestUtils;
            G = U.cornerPointBox([10 10 5], [100 100 50], 'tiltX', 20);
            P = [20 15 5; 20 15 45; 75 70 45; 75 70 5];
            G = U.fractureChain(G, U.plate(P, 1*darcy));
            r = find(strcmp(G.nnc.type, 'fracmat interior')); r = r(1:8:end);
            nrm = cross(P(2, :) - P(1, :), P(3, :) - P(1, :)); nrm = nrm / norm(nrm);
            for q = r'
                d = tc.sampledDistance(G.Matrix, G.nnc.cells(q, 1), P(1, :), nrm);
                tc.verifyEqual(G.nnc.CI(q), G.nnc.area(q) / d, 'RelTol', 2e-3);
            end
        end

        function sealBlocksFlowOnCornerPointGrid(tc)
            % a dipping plate spanning a tilted-pillar grid: sealed, it stops
            % the flow (~3e-11 on release); with k_f = k_m it is nearly
            % invisible (0.998 on release)
            U = thermalHFMTestUtils; L = [100 100 50];
            G = U.cornerPointBox([10 10 5], L, 'tiltX', 12);
            P = U.boxSection([1 -0.3 0.2], L / 2 + [0.3 0.2 0.1], L, 1e-3);
            for ratio = [1e-12, 1]
                Gs = U.fractureChain(G, U.plate(P, ratio * 100*milli*darcy));
                q = U.steadyFlux(Gs, getFaceTransmissibility(Gs, Gs.rock) .* pedfmFaceMultiplier(Gs, 1e-5), ...
                                 Gs.nnc.T) / U.steadyFluxUnfractured(Gs);
                if ratio < 1
                    tc.verifyLessThan(q, 1e-8, 'A spanning seal must stop the flow.');
                else
                    tc.verifyEqual(q, 1, 'AbsTol', 0.03);
                end
            end
        end
    end

    methods (Static)
        function G = cornerPointFaulted()
            G = computeGeometry(processGRDECL(makeModel3([20 20 10], [200 200 50])));
        end
    end

    methods (Access = private)
        function [G, plates] = cornerPointCase(~, kind)
            U = thermalHFMTestUtils;
            n = [0.5 0.3 0.81]; n = n / norm(n); u = cross(n, [0 0 1]); u = u / norm(u); v = cross(n, u);
            c = [50 50 25]; oblique = [c - 35*u - 16*v; c + 35*u - 16*v; c + 35*u + 16*v; c - 35*u + 16*v];
            switch kind
                case 'tilted'
                    G = U.cornerPointBox([10 10 5], [100 100 50], 'tiltX', 12);
                    plates = {oblique, [20 15 8; 20 15 42; 75 70 42; 75 70 8]};
                case 'twisted'
                    G = U.cornerPointBox([10 10 5], [100 100 50], 'tiltX', 8, 'tiltY', 6, 'waveZ', 2);
                    plates = {oblique, [20 15 8; 20 15 42; 75 70 42; 75 70 8]};
                case 'faulted'
                    G = TestFractureGrid.cornerPointFaulted();
                    m = [0.3 0.9 0.3]; m = m / norm(m); a = cross(m, [0 0 1]); a = a / norm(a); b = cross(m, a);
                    c = [115 53 22];
                    plates = {[90 53 10; 150 53 10; 150 53 40; 90 53 40], ...
                              [63 70 10; 63 130 10; 63 130 40; 63 70 40], ...
                              [c - 28*a - 10*b; c + 28*a - 10*b; c + 28*a + 10*b; c - 28*a + 10*b]};
            end
            G.rock = makeShaleRock(G, 100*milli*darcy, 0.2);
        end

        function A = area(~, P)
            A = 0.5 * norm(sum(cross(P, P([2:end 1], :), 2), 1));
        end

        function p = perimeter(~, P)
            p = sum(sqrt(sum((P([2:end 1], :) - P).^2, 2)));
        end

        function d = sampledDistance(~, Gm, c, p0, nrm)
        % mean |distance| to the plane over points sampled inside cell c
        % (convex, planar faces: inside = behind every face)
            X = Gm.nodes.coords(gridCellNodes(Gm, c), :);
            m = 60; s = ((1:m) - 0.5) / m; [a, b, w] = ndgrid(s, s, s);
            Q = min(X) + [a(:) b(:) w(:)] .* (max(X) - min(X));
            in = true(size(Q, 1), 1);
            faces = Gm.cells.faces(Gm.cells.facePos(c):Gm.cells.facePos(c + 1) - 1, 1);
            for f = faces'
                nf = Gm.faces.normals(f, :);
                if Gm.faces.neighbors(f, 1) ~= c, nf = -nf; end
                in = in & (Q - Gm.faces.centroids(f, :)) * nf' <= 0;
            end
            d = mean(abs((Q(in, :) - p0) * nrm'));
        end
    end
end
