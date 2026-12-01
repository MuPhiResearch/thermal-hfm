function [G, fracplanes, report] = edfmFracFracNNC(G, fracplanes, varargin)
%Fracture-fracture connections where fracture plates intersect.
%
% SYNOPSIS:
%   [G, fracplanes]         = edfmFracFracNNC(G, fracplanes)
%   [G, fracplanes, report] = edfmFracFracNNC(G, fracplanes, 'Tolerance', tol)
%
% DESCRIPTION:
%   Takes the place of fracturefractureShaleNNCs3D (shale module), with the
%   same connections (hfm, after Moinfar et al., 2014): where plates i and j
%   intersect, two fracture cells ci and cj whose cuts of the intersection
%   line overlap over a length L are connected by
%       T = Ti*Tj / (Ti + Tj),   Ti = k_i * w_i * L / d_i,
%   with w_i the aperture and d_i the mean of the distances from the line to
%   the centroids of the parts of ci on either side of it (the parts being
%   spanned by ci's vertices on that side and the ends of the overlap).
%
%   Unlike fracturefractureShaleNNCs3D it accepts fracture cells with
%   collinear vertices, which edfmFractureGrid creates next to corner-point
%   faults to keep the fracture grid conforming, and its result does not
%   depend on how the cells' nodes are numbered. (The stock routine gives up
%   to 9% different T for the same cells numbered differently; the fixed
%   hfm geometry of MRST pull request 38 agrees with this function to 1e-13.)
%
%   The geometric half connectivities w_i*L/d_i of every new row are kept in
%   G.nnc.halfCI ([n x 2], NaN on other rows). pedfmProjectionNNC turns them
%   into the row's CI and averaging weights, so that heat conduction and
%   diffusion use the same formula with conductivities in place of k.
%
%   As in fracturefractureShaleNNCs3D, plates of the same set
%   (fracplanes.SetID) are not checked against each other, parallel plates
%   are skipped, and the pairs checked are recorded in FracGrid.FracN.fracgridnnc.
%
% OPTIONAL PARAMETERS:
%   'Tolerance' - geometric tolerance [m] (default 1e-6 times the grid size).
%   'Verbose'   - one line per intersecting pair (default: mrstVerbose).
%
% RETURNS:
%   G          - with the 'fracfrac' rows appended to G.nnc (cells, T, type,
%                area 0, normal and planepoint 0, halfCI).
%   fracplanes - with field intersects updated.
%   report     - pairs checked, intersecting pairs, connections, and the
%                total length [m] of the intersection lines.
%
% SEE ALSO:
%   edfmFractureGrid, fracturefractureShaleNNCs3D, pedfmProjectionNNC

    Gm = G.Matrix;
    opt = struct('Tolerance', 1e-6 * max(max(Gm.nodes.coords) - min(Gm.nodes.coords)), ...
                 'Verbose', mrstVerbose);
    opt = merge_options(opt, varargin{:});
    tol = opt.Tolerance;

    if ~isfield(G.nnc, 'cells') || isempty(G.nnc)
        G.nnc = struct('cells', zeros(0, 2), 'T', zeros(0, 1), 'type', {cell(0, 1)}, ...
                       'area', zeros(0, 1), 'normal', zeros(0, 3), 'planepoint', zeros(0, 3));
    end
    n0 = size(G.nnc.cells, 1);
    if ~isfield(G.nnc, 'halfCI'), G.nnc.halfCI = nan(n0, 2); end
    assert(size(G.nnc.halfCI, 1) == n0, 'edfmFracFracNNC:align', 'G.nnc.halfCI is not row-aligned.');

    names = fieldnames(G.FracGrid);
    pl = cellfun(@(f) plateData(G.FracGrid.(f), fracplanes), names, 'UniformOutput', false);
    pl = vertcat(pl{:});

    rows = zeros(0, 2); T = zeros(0, 1); half = zeros(0, 2);
    report = struct('pairsChecked', 0, 'pairsIntersecting', 0, 'connections', 0, 'length', 0);
    for i = 1:numel(pl) - 1
        for j = i + 1:numel(pl)
            if ismember(j, G.FracGrid.(names{i}).fracgridnnc), continue; end
            G.FracGrid.(names{i}).fracgridnnc(end + 1) = j;
            G.FracGrid.(names{j}).fracgridnnc(end + 1) = i;
            report.pairsChecked = report.pairsChecked + 1;
            A = pl(i); B = pl(j);
            if isfield(fracplanes, 'SetID') && isequal(fracplanes(A.plane).SetID, fracplanes(B.plane).SetID)
                continue
            end
            t = cross(A.normal, B.normal);
            if norm(t) < 1e-9 || any(A.hi < B.lo - tol) || any(B.hi < A.lo - tol), continue; end
            t = t / norm(t);
            % a point on both planes, closest to the plates
            x0 = [A.normal; B.normal; t] \ [A.normal * A.point'; B.normal * B.point'; t * (A.point + B.point)' / 2];
            x0 = x0';
            [a1, b1] = lineInPolygon(A.poly, A.normal, x0, t, -inf, inf, tol);
            [a2, b2] = lineInPolygon(B.poly, B.normal, x0, t, a1, b1, tol);
            if ~(b2 - a2 > tol), continue; end
            [ci, Ia] = cellIntervals(A, x0, t, a2, b2, tol);
            [cj, Ib] = cellIntervals(B, x0, t, a2, b2, tol);
            if isempty(ci) || isempty(cj), continue; end
            lo = max(Ia(:, 1), Ib(:, 1)'); hi = min(Ia(:, 2), Ib(:, 2)');
            [p, q] = find(hi - lo > tol);
            if isempty(p), continue; end
            p = p(:); q = q(:);
            ix = sub2ind(size(hi), p, q);
            % columns, also when one plate has a single cell on the line
            % (lo and hi are then vectors and keep their own orientation)
            s0 = reshape(lo(ix), [], 1); L = reshape(hi(ix), [], 1) - s0;
            da = arrayfun(@(k) sideDistance(A, ci(p(k)), x0, t, s0(k), s0(k) + L(k), tol), (1:numel(p))');
            db = arrayfun(@(k) sideDistance(B, cj(q(k)), x0, t, s0(k), s0(k) + L(k), tol), (1:numel(p))');
            ok = da > 0 & db > 0;
            ca = A.aperture * L(ok) ./ da(ok);
            cb = B.aperture * L(ok) ./ db(ok);
            ga = A.start - 1 + ci(p(ok)); gb = B.start - 1 + cj(q(ok));
            Ta = A.perm(ci(p(ok))) .* ca; Tb = B.perm(cj(q(ok))) .* cb;
            rows = [rows; ga, gb]; %#ok<AGROW>
            T    = [T; Ta .* Tb ./ (Ta + Tb)]; %#ok<AGROW>
            half = [half; ca, cb]; %#ok<AGROW>
            report.pairsIntersecting = report.pairsIntersecting + 1;
            report.connections = report.connections + nnz(ok);
            report.length = report.length + b2 - a2;
            fracplanes = addIntersect(fracplanes, A.plane, B.plane);
            fracplanes = addIntersect(fracplanes, B.plane, A.plane);
            dispif(opt.Verbose, 'Fractures %d and %d: %d connections over %.4g m\n', ...
                A.plane, B.plane, nnz(ok), b2 - a2);
        end
    end
    % rows as fracturefractureShaleNNCs3D: cells sorted within the row
    sw = rows(:, 1) > rows(:, 2);
    rows(sw, :) = rows(sw, [2 1]); half(sw, :) = half(sw, [2 1]);
    m = size(rows, 1);
    G.nnc.cells      = [G.nnc.cells; rows];
    G.nnc.T          = [G.nnc.T(:); T];
    G.nnc.type       = [G.nnc.type(:); repmat({'fracfrac'}, m, 1)];
    G.nnc.area       = [G.nnc.area(:); zeros(m, 1)];
    G.nnc.normal     = [G.nnc.normal; zeros(m, 3)];
    G.nnc.planepoint = [G.nnc.planepoint; zeros(m, 3)];
    G.nnc.halfCI     = [G.nnc.halfCI; half];
end

% -------------------------------------------------------------------------
function D = plateData(F, fracplanes)
% plate polygon and normal, and every fracture cell as an ordered polygon
    D.plane = F.fracplanenumber;
    D.poly = F.points;
    D.normal = newellNormal(F.points);
    D.point = mean(F.points, 1);
    D.lo = min(F.points, [], 1); D.hi = max(F.points, [], 1);
    D.start = F.cells.start;
    D.perm = F.rock.perm(:, 1);
    D.aperture = fracplanes(D.plane).aperture;
    nc = F.cells.num; n2 = size(F.nodes2D.coords, 1);
    % the first nc faces of the extruded grid are the cells' bottom faces,
    % with the nodes in order around the cell (makeLayeredGrid)
    np = F.faces.nodePos;
    assert(all(F.faces.neighbors(1:nc, 2) == (1:nc)') && all(F.faces.nodes(np(1):np(nc + 1) - 1) <= n2), ...
        'edfmFracFracNNC:grid', 'Fracture grid %d is not an extruded 2D grid.', D.plane);
    D.cells = cell(nc, 1);
    for c = 1:nc
        V = F.nodes2D.coords(F.faces.nodes(np(c):np(c + 1) - 1), :);
        if newellNormal(V) * D.normal' < 0, V = flipud(V); end
        D.cells{c} = V;
    end
    allV = vertcat(D.cells{:});
    D.cellOfVertex = rldecode((1:nc)', cellfun(@(V) size(V, 1), D.cells));
    D.vertices = allV;
end

function [a, b] = lineInPolygon(V, n, x0, t, a, b, tol)
% part [a, b] of the line x0 + s*t (in the polygon's plane) inside the convex
% polygon V (counterclockwise about n), within the given range. A line along
% an edge (within tol) counts as inside, so both cells next to it get it.
    m = size(V, 1);
    for e = 1:m
        w = cross(n, V(mod(e, m) + 1, :) - V(e, :));    % inward
        g0 = (x0 - V(e, :)) * w'; g1 = t * w';
        if abs(g1) <= 1e-12 * norm(w)
            if g0 < -tol * norm(w), a = inf; b = -inf; return; end
        elseif g1 > 0
            a = max(a, -g0 / g1);
        else
            b = min(b, -g0 / g1);
        end
    end
end

function [c, I] = cellIntervals(D, x0, t, a, b, tol)
% cells of the plate crossed by the segment [a, b] of the line, with the part
% of the segment inside each
    m = cross(D.normal, t);                             % in-plane normal of the line
    h = (D.vertices - x0) * m';
    nc = numel(D.cells);
    cross_ = accumarray(D.cellOfVertex, h, [nc 1], @min) <= tol & ...
             accumarray(D.cellOfVertex, h, [nc 1], @max) >= -tol;
    c = find(cross_); I = zeros(numel(c), 2);
    for k = 1:numel(c)
        [I(k, 1), I(k, 2)] = lineInPolygon(D.cells{c(k)}, D.normal, x0, t, a, b, tol);
    end
    keep = I(:, 2) - I(:, 1) > tol;
    c = c(keep); I = I(keep, :);
end

function d = sideDistance(D, c, x0, t, s0, s1, tol)
% hfm's d_f: mean distance from the line to the centroids of the two parts
% of cell c, each spanned by c's vertices on that side and the overlap ends
    V = D.cells{c};
    m = cross(D.normal, t);
    h = (V - x0) * m';
    ends = [x0 + s0 * t; x0 + s1 * t];
    dist = zeros(1, 2);
    sides = {h > tol, h < -tol};
    for k = 1:2
        Q = [V(sides{k}, :); ends];
        dist(k) = abs((polygonCentroid(Q, D.normal) - x0) * m');
    end
    d = mean(dist);
end

function x = polygonCentroid(Q, n)
% area centroid of the convex hull of the points Q (in a plane with normal n);
% the mean of the points if there are at most three
    if size(Q, 1) <= 3, x = mean(Q, 1); return; end
    c = mean(Q, 1);
    e1 = Q(1, :) - c; e1 = e1 / norm(e1); e2 = cross(n, e1);
    u = (Q - c) * e1'; v = (Q - c) * e2';
    [~, o] = sort(atan2(v, u)); u = u(o); v = v(o);
    u2 = u([2:end 1]); v2 = v([2:end 1]);
    w = u .* v2 - u2 .* v; A = sum(w) / 2;
    if abs(A) < eps, x = c; return; end
    x = c + (sum((u + u2) .* w) / (6 * A)) * e1 + (sum((v + v2) .* w) / (6 * A)) * e2;
end

function fp = addIntersect(fp, k, l)
    if ~isfield(fp, 'intersects') || isempty(fp(k).intersects)
        fp(k).intersects = l;
    elseif ~ismember(l, fp(k).intersects)
        fp(k).intersects = [fp(k).intersects; l];
    end
end
