classdef thermalHFMTestUtils
%THERMALHFMTESTUTILS  Fixtures and steady solvers shared by the thermal-hfm tests.

    methods (Static)
        function loadModules()
            mrstModule add hfm shale geothermal compositional ad-core ad-props thermal-hfm
            gravity reset off
            mrstVerbose off
        end

        function G = buildPEDFM(dims, L, fracs, varargin)
        % Cartesian box with fractures, through the thermal-hfm chain
        % (see fractureChain). Matrix k = 100 mD, phi = 0.2.
            G = thermalHFMTestUtils.fractureChain(computeGeometry(cartGrid(dims, L)), fracs, varargin{:});
        end

        function G = fractureChain(G, fracs, varargin)
        % matrix grid + fractures -> fracture grid, fracture-matrix,
        % fracture-fracture and projected (pEDFM) connections:
        %   edfmFractureGrid -> fracturematrixShaleNNC3D -> edfmFracFracNNC
        %   -> pedfmProjectionNNC
        % 'chain', 'shale' uses EDFMshalegrid and fracturefractureShaleNNCs3D
        % instead (Cartesian grids).
            opt = struct('tol', 1e-3, 'km', 100*milli*darcy, 'projection', true, 'sealed', [], ...
                         'chain', 'thermal-hfm');
            opt = merge_options(opt, varargin{:});
            G.rock = makeShaleRock(G, opt.km, 0.2);
            shale = strcmp(opt.chain, 'shale');
            if shale
                [G, fp] = EDFMshalegrid(G, fracs, 'Tolerance', opt.tol, 'Verbose', false);
            else
                [G, fp] = edfmFractureGrid(G, fracs, 'Tolerance', opt.tol, 'Verbose', false);
            end
            evalc('G = fracturematrixShaleNNC3D(G, opt.tol);');
            if numel(fracs) > 1 && shale
                evalc('[G, ~] = fracturefractureShaleNNCs3D(G, fp, opt.tol, ''Verbose'', false);');
            elseif numel(fracs) > 1
                G = edfmFracFracNNC(G, fp, 'Tolerance', opt.tol, 'Verbose', false);
            end
            if opt.projection
                G = pedfmProjectionNNC(G, 'sealed', opt.sealed);
            end
        end

        function G = cornerPointBox(dims, L, varargin)
        % corner-point grid (processGRDECL) of the box [0, L], deformed inside:
        %   'tiltX'/'tiltY' - pillar tilt amplitude [m] (zero on the box faces)
        %   'waveZ'         - undulation amplitude [m] of the inner layer surfaces
        % Tilt in one direction keeps the faces planar; tilt in both and
        % undulation make them non-planar.
            opt = struct('tiltX', 0, 'tiltY', 0, 'waveZ', 0);
            opt = merge_options(opt, varargin{:});
            nx = dims(1); ny = dims(2); nz = dims(3);
            xs = linspace(0, L(1), nx + 1); ys = linspace(0, L(2), ny + 1); zs = linspace(0, L(3), nz + 1);
            [X, Y] = ndgrid(xs, ys);
            ax = opt.tiltX * sin(pi * X / L(1)); ay = opt.tiltY * sin(pi * Y / L(2));
            top = [X(:) + ax(:), Y(:) + ay(:), zeros(numel(X), 1)];
            bot = [X(:) - ax(:), Y(:) - ay(:), L(3) * ones(numel(X), 1)];
            gd.cartDims = [nx ny nz];
            gd.COORD = reshape([top bot]', [], 1);
            [i, j, k] = ndgrid(1:2*nx, 1:2*ny, 1:2*nz);
            ip = floor(i / 2) + 1; jp = floor(j / 2) + 1; ks = floor(k / 2) + 1;   % pillar / surface of each corner
            inner = ks > 1 & ks < nz + 1;
            Z = zs(ks) + inner .* opt.waveZ .* sin(pi * xs(ip) / L(1)) .* sin(pi * ys(jp) / L(2));
            gd.ZCORN = Z(:);
            gd.ACTNUM = ones(nx * ny * nz, 1, 'int32');
            G = computeGeometry(processGRDECL(gd));
        end

        function fr = plate(P, k, varargin)
        % fracture plane struct for edfmFractureGrid
            opt = struct('aperture', 0.04, 'poro', 0.2);
            opt = merge_options(opt, varargin{:});
            fr = struct('points', P, 'aperture', opt.aperture, 'poro', opt.poro, 'perm', k);
        end

        function P = boxSection(n, c, L, margin)
        % polygon of the plane (n, c) inside the box [0, L], pulled in by margin
            n = n / norm(n);
            u = cross(n, [0 0 1]); if norm(u) < 1e-8, u = [1 0 0]; end
            u = u / norm(u); v = cross(n, u); R = 10 * max(L);
            P = [c - R*u - R*v; c + R*u - R*v; c + R*u + R*v; c - R*u + R*v];
            for d = 1:3
                e = zeros(1, 3); e(d) = 1;
                P = thermalHFMTestUtils.clip(P, zeros(1, 3), -e);
                P = thermalHFMTestUtils.clip(P, L(d) * e, e);
            end
            cP = mean(P, 1); r = sqrt(sum((P - cP).^2, 2));
            P = cP + (P - cP) .* (1 - margin ./ r);
        end

        function q = steadyFlux(G, Tface, Tnnc)
        % unit pressure drop west (x=0) -> east (x=xmax); flux out of the east face
            xmax = max(G.Matrix.nodes.coords(:, 1));
            N  = double(G.faces.neighbors); in = all(N > 0, 2);
            pairs = [N(in, :); double(G.nnc.cells)];
            T = [Tface(in); Tnnc(:)];
            q = thermalHFMTestUtils.solveDirichlet(G, pairs, T, Tface, xmax);
        end

        function q = steadyFluxUnfractured(G)
            Gm = G.Matrix;
            T  = getFaceTransmissibility(Gm, makeRock(Gm, G.rock.perm(1:Gm.cells.num, 1), 0.2));
            xmax = max(Gm.nodes.coords(:, 1));
            N = double(Gm.faces.neighbors); in = all(N > 0, 2);
            q = thermalHFMTestUtils.solveDirichlet(Gm, N(in, :), T(in), T, xmax);
        end

        function q = solveDirichlet(G, pairs, T, Tface, xmax)
            nc = G.cells.num;
            A = sparse([pairs(:, 1); pairs(:, 2); pairs(:, 1); pairs(:, 2)], ...
                       [pairs(:, 1); pairs(:, 2); pairs(:, 2); pairs(:, 1)], [T; T; -T; -T], nc, nc);
            fn = double(G.faces.neighbors); xc = G.faces.centroids(:, 1);
            w = find(abs(xc) < 1e-9 & any(fn > 0, 2));
            e = find(abs(xc - xmax) < 1e-9 & any(fn > 0, 2));
            cw = sum(fn(w, :), 2); ce = sum(fn(e, :), 2);
            A = A + sparse(cw, cw, Tface(w), nc, nc) + sparse(ce, ce, Tface(e), nc, nc);
            A = A + 1e-30 * speye(nc);                     % isolated cells (no links) stay solvable
            ws = warning('off', 'MATLAB:nearlySingularMatrix');   % seals: T ~ 1e-25
            x = A \ accumarray(cw, Tface(w), [nc 1]);
            warning(ws);
            q = sum(Tface(e) .* x(ce));
        end

        function [Tface, Tnnc] = heatTransmissibility(G, lambdaR, lambdaF)
        % static rock + fluid heat transmissibilities of the pEDFM grid
            rock = addThermalRockProps(G.rock, 'lambdaR', lambdaR, 'rhoR', 2700, 'CpR', 880);
            fluid = struct('lambdaF', lambdaF);
            G = computeThermalNNCTransFracMatrix(G, rock, fluid);
            pv = poreVolume(G, rock); vol = G.cells.volumes;
            mult = pedfmFaceMultiplier(G, 1e-5);
            Tface = (getFaceTransmissibility(G, struct('perm', lambdaR * (vol - pv) ./ vol)) + ...
                     getFaceTransmissibility(G, struct('perm', lambdaF * pv ./ vol))) .* mult;
            Tnnc = G.nnc.transHr + G.nnc.transHf;
        end

        function q = conductionUnfractured(G, lambdaR, lambdaF)
            Gm = G.Matrix; rock = makeRock(Gm, 1, 0.2);
            pv = poreVolume(Gm, rock); vol = Gm.cells.volumes;
            T = getFaceTransmissibility(Gm, struct('perm', lambdaR * (vol - pv) ./ vol)) + ...
                getFaceTransmissibility(Gm, struct('perm', lambdaF * pv ./ vol));
            xmax = max(Gm.nodes.coords(:, 1));
            N = double(Gm.faces.neighbors); in = all(N > 0, 2);
            q = thermalHFMTestUtils.solveDirichlet(Gm, N(in, :), T(in), T, xmax);
        end

        function out = clip(P, p0, nOut)
            out = zeros(0, 3); m = size(P, 1); d = (P - p0) * nOut';
            for i = 1:m
                j = mod(i, m) + 1;
                if d(i) <= 0, out(end+1, :) = P(i, :); end %#ok<AGROW>
                if d(i) * d(j) < 0
                    out(end+1, :) = P(i, :) + d(i) / (d(i) - d(j)) * (P(j, :) - P(i, :)); %#ok<AGROW>
                end
            end
        end
    end
end
