function [G, fracplanes, report] = edfmFractureGrid(G, fracplanes, varargin)
%Fracture grids for EDFM and pEDFM on corner-point and other general grids.
%
% SYNOPSIS:
%   [G, fracplanes]         = edfmFractureGrid(G, fracplanes)
%   [G, fracplanes, report] = edfmFractureGrid(G, fracplanes, 'pn1', pv1, ...)
%
% DESCRIPTION:
%   Takes the place of EDFMshalegrid (shale module) in the EDFM/pEDFM chain
%   and, unlike it, works on corner-point grids (processGRDECL), faults
%   included, and on any other grid with computeGeometry geometry:
%
%       edfmFractureGrid -> fracturematrixShaleNNC3D -> edfmFracFracNNC
%       -> pedfmProjectionNNC -> computeThermalNNCTransFracMatrix
%
%   Each fracture plate (a convex planar polygon) is cut into one fracture
%   cell per matrix cell it crosses:
%
%   1. The plane cuts every face near the plate once, along the straight
%      segment between the points where it crosses the face's edges (exact
%      for planar faces). The two cells of a face share its cut and the
%      cells around a grid edge share its crossing point, so the cuts tile
%      the plane without gaps, overlaps or T-junctions, on faulted grids
%      too (processGRDECL splits fault faces into parts with one cell on
%      either side). On faults, processGRDECL places nodes on curved layer
%      lines, so a cell's faces can miss each other by a few centimetres;
%      such a cut is closed across the crack.
%   2. Each cell's cut polygon is clipped to the plate.
%   3. The pieces form a 2D grid on the plate (points closer than the
%      tolerance are merged), extruded to the aperture as in EDFMshalegrid.
%
%   A plate lying ON matrix faces belongs to the cells on the negative side
%   of its plane (normal from the order of the plate's vertices); points on
%   the plane count as the positive side, as in pedfmProjectionNNC, whose
%   projection then links the plate to the cells on the other side and
%   closes the faces between. All fracture-matrix connections are of type
%   'fracmat interior'.
%
%   Plates may extend beyond the grid or into inactive cells: the part
%   outside is dropped, and report.coverage gives the share of each plate
%   that was kept (with a warning below 99.9%). A plate that cuts no active
%   cell is left out with a warning (report.cells = 0; it stays unprocessed
%   and gets no FracGrid entry).
%
% REQUIRED PARAMETERS:
%   G          - matrix grid with geometry and G.rock (one permeability
%                column), or a grid returned by this function or by
%                EDFMshalegrid, to which further fractures are added.
%   fracplanes - struct array with fields points (vertices of a convex planar
%                polygon, in order), aperture, perm and poro.
%
% OPTIONAL PARAMETERS:
%   'Tolerance'    - distance [m] within which a grid node counts as lying on
%                    a plate's plane and two points count as one (default
%                    1e-6 times the size of the grid).
%   'fracturelist' - fractures to process (default: all not yet processed).
%   'Verbose'      - one line per fracture (default: mrstVerbose).
%   'cells'        - matrix cells the plates may cut (indices or a logical
%                    mask; default all), e.g. the reservoir layers of a
%                    corner-point grid, so that a vertical plate stops at the
%                    layers it belongs to even where they dip.
%
% RETURNS:
%   G          - global grid as from EDFMshalegrid: G.Matrix, G.FracGrid.FracN
%                (prism grid of a plate with matrix_connection, rock, points
%                and fracplanenumber), and the cells, faces and nodes of all.
%   fracplanes - with the fields normal, processed and fracgrid.
%   report     - one entry per processed fracture: plane, cells, area (kept,
%                m^2), coverage (kept / plate area), components (connected
%                parts of its grid), openCuts (cuts that did not close even
%                across cracks and were left out; 0 unless the grid is broken).
%
% SEE ALSO:
%   EDFMshalegrid, pedfmProjectionNNC, processGRDECL

    assert(isfield(G, 'rock') && isfield(G.rock, 'perm'), 'edfmFractureGrid:rock', ...
        'G needs G.rock with permeability (the fracture rock is appended to it).');
    assert(size(G.rock.perm, 2) == 1, 'edfmFractureGrid:rock', ...
        'G.rock.perm must have one column, as in the shale EDFM chain.');
    if ~isfield(G, 'Matrix')
        Gt = G; Gt.Matrix = G; Gt.FracGrid = struct(); Gt.nnc = []; G = Gt;
    end
    Gm = G.Matrix;
    span = max(Gm.nodes.coords) - min(Gm.nodes.coords);
    opt = struct('Tolerance', 1e-6 * max(span), 'fracturelist', 1:numel(fracplanes), ...
                 'Verbose', mrstVerbose, 'cells', []);
    opt = merge_options(opt, varargin{:});
    tol = opt.Tolerance;
    allowed = true(Gm.cells.num, 1);
    if ~isempty(opt.cells)
        allowed(:) = false; allowed(opt.cells) = true;
    end

    if ~isfield(fracplanes, 'processed'), [fracplanes.processed] = deal(false); end
    flist = reshape(opt.fracturelist, 1, []);
    flist = flist(~[fracplanes(flist).processed]);

    topo = gridTopology(Gm);
    Fnew = cell(numel(flist), 1);
    report = struct('plane', {}, 'cells', {}, 'area', {}, 'coverage', {}, ...
                    'components', {}, 'openCuts', {});
    for q = 1:numel(flist)
        i = flist(q);
        [P, n] = checkPlate(fracplanes(i).points, tol, i);
        fracplanes(i).normal = n;
        [F, rep] = plateGrid(Gm, topo, P, n, fracplanes(i).aperture, tol, allowed);
        rep.plane = i;
        report(q) = orderfields(rep, report);
        if rep.cells == 0
            warning('edfmFractureGrid:empty', ...
                'Fracture %d does not cut any active cell and is left out.', i);
            continue
        end
        if rep.coverage < 0.999
            warning('edfmFractureGrid:partial', ...
                'Fracture %d: %.1f%% of the plate lies outside the active cells and is left out.', ...
                i, 100 * (1 - rep.coverage));
        elseif rep.components > 1
            warning('edfmFractureGrid:fragmented', ...
                'Fracture %d lies inside the grid, but its grid has %d disconnected parts.', ...
                i, rep.components);
        end
        if rep.openCuts > 0
            warning('edfmFractureGrid:openCuts', ...
                ['Fracture %d: the cut of %d cell(s) did not close and was left out; ', ...
                 'check the grid or loosen the tolerance.'], i, rep.openCuts);
        end
        dispif(opt.Verbose, 'Fracture %d: %d cells, %.6g m^2 (%.4f%% of the plate), %d part(s)\n', ...
            i, rep.cells, rep.area, 100 * rep.coverage, rep.components);
        F.points = P;
        Fnew{q} = F;
    end

    % append to G.FracGrid exactly as EDFMshalegrid does
    FG = G.FracGrid;
    cstart = G.cells.num + 1; fstart = G.faces.num + 1; nstart = G.nodes.num + 1;
    last = numel(fieldnames(FG));
    for q = 1:numel(flist)
        if isempty(Fnew{q}), continue; end
        last = last + 1;
        i = flist(q); name = sprintf('Frac%d', last);
        F = Fnew{q}; nc = F.cells.num;
        F.cells.start = cstart; F.faces.start = fstart; F.nodes.start = nstart;
        cstart = cstart + nc; fstart = fstart + F.faces.num; nstart = nstart + F.nodes.num;
        F.rock.perm     = ones(nc, 1) * fracplanes(i).perm;
        F.rock.poro     = ones(nc, 1) * fracplanes(i).poro;
        F.rock.isMatrix = zeros(nc, 1);
        F.fracplanenumber = i;
        F.matrixnnc   = false;
        F.fracgridnnc = [];
        F.gridtype    = F.type;
        F = rmfield(F, 'type');
        FG.(name) = F;
        fracplanes(i).fracgrid  = last;
        fracplanes(i).processed = true;
    end
    Gt = G.Matrix; Gt.FracGrid = FG; Gt.nnc = G.nnc;
    G = assembleShaleGlobalGrid(Gt);
end

% -------------------------------------------------------------------------
function topo = gridTopology(Gm)
% cell-node incidence, cell boxes and face centres (node averages, as the
% face model of computeGeometry) of the matrix grid
    nc = Gm.cells.num;
    [cn, cpos] = gridCellNodes(Gm, 1:nc);
    topo.cn = double(cn);
    topo.cellOfNode = rldecode((1:nc)', diff(cpos));
    topo.nNodes = diff(cpos);
    X = Gm.nodes.coords(topo.cn, :);
    topo.lo = zeros(nc, 3); topo.hi = zeros(nc, 3);
    for d = 1:3
        topo.lo(:, d) = accumarray(topo.cellOfNode, X(:, d), [nc 1], @min);
        topo.hi(:, d) = accumarray(topo.cellOfNode, X(:, d), [nc 1], @max);
    end
    nf = Gm.faces.num; np = double(Gm.faces.nodePos);
    faceOfNode = rldecode((1:nf)', diff(np));
    topo.faceCentre = zeros(nf, 3);
    for d = 1:3
        topo.faceCentre(:, d) = accumarray(faceOfNode, Gm.nodes.coords(Gm.faces.nodes, d), [nf 1]) ./ diff(np);
    end
end

% -------------------------------------------------------------------------
function [P, n] = checkPlate(P, tol, i)
% plate vertices without repeats, with its unit normal; must be planar and convex
    keep = sqrt(sum((P - P([end 1:end-1], :)).^2, 2)) > tol;
    P = P(keep, :);
    assert(size(P, 1) >= 3, 'edfmFractureGrid:plate', 'Fracture %d has fewer than 3 distinct vertices.', i);
    n = newellNormal(P);
    diam = max(max(P, [], 1) - min(P, [], 1));
    off = abs((P - mean(P, 1)) * n');
    assert(max(off) <= max(tol, 1e-9 * diam), 'edfmFractureGrid:plate', ...
        'Fracture %d is not planar (a vertex lies %.3g m off its plane).', i, max(off));
    e = P([2:end 1], :) - P;
    turn = cross(e, e([2:end 1], :), 2) * n';
    assert(all(turn >= -tol * diam), 'edfmFractureGrid:plate', ...
        'Fracture %d is not convex (or its vertices are not in order).', i);
end

% -------------------------------------------------------------------------
function [F, rep] = plateGrid(Gm, topo, P, n, aperture, tol, allowed)
% fracture grid of one plate
    p0 = mean(P, 1);
    e1 = P(2, :) - P(1, :); e1 = e1 - (e1 * n') * n; e1 = e1 / norm(e1);
    e2 = cross(n, e1);
    to2D = @(Y) [Y * e1', Y * e2'];
    plate2D = to2D(P - p0);                         % counterclockwise
    plateArea = polyArea(plate2D);

    % signed distances of the nodes to the plane; |s| < tol is on the plane,
    % and on-plane counts as the positive side (half-open)
    X = Gm.nodes.coords - p0;
    s = X * n';
    s(abs(s) < tol) = 0;
    nNeg = accumarray(topo.cellOfNode, double(s(topo.cn) < 0), [Gm.cells.num 1]);
    lo = min(P, [], 1) - tol; hi = max(P, [], 1) + tol;
    cand = find(nNeg > 0 & nNeg < topo.nNodes & all(topo.hi >= lo, 2) & all(topo.lo <= hi, 2) & allowed);
    rep = struct('cells', 0, 'area', 0, 'coverage', 0, 'components', 0, 'openCuts', 0);
    F = [];
    if isempty(cand), return; end

    % cuts of the faces of the candidate cells (each face once)
    fpos = double(Gm.cells.facePos);
    inc = mcolon(fpos(cand), fpos(cand + 1) - 1);
    [uf, ~, incFace] = unique(Gm.cells.faces(inc, 1));
    incCell = rldecode((1:numel(cand))', fpos(cand + 1) - fpos(cand));
    sCentre = (topo.faceCentre(uf, :) - p0) * n';
    sCentre(abs(sCentre) < tol) = 0;
    [segPt, segFace, pts] = faceCuts(Gm, uf, X, s, sCentre);
    if isempty(segPt), return; end

    % one id per point (crossings shared by faces are identical; others that
    % agree to the tolerance, e.g. at hanging nodes of faults, are merged)
    pts2D = to2D(pts);
    [W, ~, wid] = uniquetol(pts2D, tol, 'ByRows', true, 'DataScale', 1);
    seg = reshape(wid(segPt), [], 2);
    [segFace, o] = sort(segFace); seg = seg(o, :);
    segPos = cumsum([1; accumarray(segFace, 1, [numel(uf) 1])]);

    % cut polygon of every candidate cell, clipped to the plate
    pieces = {}; host = zeros(0, 1); openCuts = 0;
    [incCell, o] = sort(incCell); incFace = incFace(o);
    cellPos = cumsum([1; accumarray(incCell, 1, [numel(cand) 1])]);
    for c = 1:numel(cand)
        fl = incFace(cellPos(c):cellPos(c + 1) - 1);
        S = seg(mcolon(segPos(fl), segPos(fl + 1) - 1), :);
        if isempty(S), continue; end
        ext = W(unique(S(:)), :);
        [loops, nOpen] = chainLoops(S, W, max(tol, 0.05 * max(max(ext, [], 1) - min(ext, [], 1))));
        openCuts = openCuts + nOpen;
        for k = 1:numel(loops)
            Q = W(loops{k}, :);
            a = polyArea(Q);
            if abs(a) <= tol^2, continue; end
            if a < 0, Q = flipud(Q); end
            Q = clipToPlate(Q, plate2D);
            if size(Q, 1) < 3 || polyArea(Q) <= tol^2, continue; end
            pieces{end + 1, 1} = Q; %#ok<AGROW>
            host(end + 1, 1) = cand(c); %#ok<AGROW>
        end
    end

    % 2D grid of the pieces
    rep.openCuts = openCuts;
    [V, cellNodes, host] = weldPieces(pieces, host, tol);
    if isempty(cellNodes), return; end
    G2 = polygonGrid(V, cellNodes);
    area = cellfun(@(c) polyArea(V(c, :)), cellNodes);
    N = G2.faces.neighbors(all(G2.faces.neighbors > 0, 2), :);
    rep.cells = G2.cells.num;
    rep.area = sum(area);
    rep.coverage = rep.area / plateArea;
    rep.components = max(conncomp(graph(N(:, 1), N(:, 2), [], G2.cells.num)));

    % extrude to the aperture (as fractureplanegeneralgrid)
    X3 = p0 + V(:, 1) * e1 + V(:, 2) * e2;
    F = makeLayeredGrid(G2, 1);
    F.nodes.coords = [X3 - n * aperture / 2; X3 + n * aperture / 2];
    F = computeGeometry(F);
    assert(all(F.cells.volumes > 0), 'edfmFractureGrid:orientation', 'Fracture cells came out inverted.');
    if isfield(Gm.faces, 'tag'), F.faces.tag = zeros(F.faces.num, 1); end
    F.type = 'General';
    F.nodes2D.coords = X3;
    nc = F.cells.num;
    F.matrix_connection.cells      = host;
    F.matrix_connection.area       = area;
    F.matrix_connection.type       = 2 * ones(nc, 1);         % 'fracmat interior'
    F.matrix_connection.normal     = repmat(n, nc, 1);
    F.matrix_connection.planepoint = repmat(P(1, :), nc, 1);
end

% -------------------------------------------------------------------------
function [segPt, segFace, pts] = faceCuts(Gm, uf, X, s, sCentre)
% Cut of each face uf(k) by the plane: the segments between the points where
% the plane crosses the face's edges. Returns the segment endpoints (indices
% into pts, one row per segment) and the local face of each segment.
    np = double(Gm.faces.nodePos);
    nr = np(uf + 1) - np(uf);
    a  = double(Gm.faces.nodes(mcolon(np(uf), np(uf + 1) - 1)));
    fo = rldecode((1:numel(uf))', nr);
    last = cumsum(nr); first = last - nr + 1;
    nxt = (2:numel(a) + 1)'; nxt(last) = first;
    b  = a(nxt);
    pb = s(b) >= 0;
    chg = find((s(a) >= 0) ~= pb);                  % crossing edges, in ring order per face
    pts = edgePoint(X(a(chg), :), s(a(chg)), X(b(chg), :), s(b(chg)));
    fc = fo(chg);
    nCross = accumarray(fc, 1, [numel(uf) 1]);
    cpos = cumsum([1; nCross]);
    % two crossings: one segment
    two = find(nCross == 2);
    segPt = [cpos(two), cpos(two) + 1];
    segFace = two;
    % four or more (a twisted face): the arcs of the face's boundary between
    % consecutive crossings alternate sides; the segments close off the arcs
    % on the side opposite to the face centre (computeGeometry's face model)
    for k = reshape(find(nCross >= 4), 1, [])
        j = cpos(k):cpos(k + 1) - 1;
        arcSide = pb(chg(j));                       % side of the arc after crossing j
        sel = find(arcSide ~= (sCentre(k) >= 0));
        nxtC = j([2:end 1]);
        segPt = [segPt; [j(sel)', nxtC(sel)']]; %#ok<AGROW>
        segFace = [segFace; repmat(k, numel(sel), 1)]; %#ok<AGROW>
    end
end

function Xp = edgePoint(Xa, sa, Xb, sb)
% where the plane crosses the edges a-b (sa, sb on opposite sides), computed
% from the negative end so that every face of an edge gets the same bits
    sw = sa >= 0;
    Xn = Xa; Xn(sw, :) = Xb(sw, :);
    Xq = Xb; Xq(sw, :) = Xa(sw, :);
    sn = sa; sn(sw) = sb(sw);
    sq = sb; sq(sw) = sa(sw);
    Xp = Xn + (sn ./ (sn - sq)) .* (Xq - Xn);
    on = sq == 0;
    Xp(on, :) = Xq(on, :);
end

% -------------------------------------------------------------------------
function [loops, nOpen] = chainLoops(S, W, gap)
% Closed loops (point ids) formed by the undirected segments S of one cell.
% A cut can come out open where the cell's faces do not meet exactly: on
% faults, processGRDECL puts the nodes that split a face on the curved layer
% line, off the straight edge of the face above or below (3 cm typically on
% Norne, at most 1.5% of the cell's cut). Open chains are joined at their
% nearest loose ends, if closer than gap (W: point coordinates). The joining
% edge lies on the crack, which the cells meeting there share, so their
% pieces still share edges. nOpen counts the chains left open.
    S = S(S(:, 1) ~= S(:, 2), :);
    used = false(size(S, 1), 1);
    loops = {}; paths = {};
    while ~all(used)
        e = find(~used, 1); used(e) = true;
        path = S(e, :);
        for pass = 1:2                                  % extend both ends
            while path(end) ~= path(1)
                k = find(~used & (S(:, 1) == path(end) | S(:, 2) == path(end)), 1);
                if isempty(k), break; end
                used(k) = true;
                path(end + 1) = S(k, 1) + S(k, 2) - path(end); %#ok<AGROW>
            end
            if path(end) == path(1), break; end
            path = fliplr(path);
        end
        if path(end) == path(1)
            if numel(path) > 3, loops = [loops, simpleLoops(path(1:end - 1))]; end %#ok<AGROW>
        else
            paths{end + 1} = path; %#ok<AGROW>
        end
    end
    nOpen = 0;
    while ~isempty(paths)
        p = paths{1}; paths(1) = [];
        while true
            tail = W(p(end), :);
            best = norm(W(p(1), :) - tail); other = 0; flip = false;
            for q = 1:numel(paths)
                d = [norm(W(paths{q}(1), :) - tail), norm(W(paths{q}(end), :) - tail)];
                if min(d) < best
                    [best, j] = min(d); other = q; flip = j == 2;
                end
            end
            if best > gap, nOpen = nOpen + 1; break; end
            if other == 0                               % close on itself
                if numel(p) >= 3, loops = [loops, simpleLoops(p)]; end %#ok<AGROW>
                break
            end
            nxt = paths{other}; paths(other) = [];
            if flip, nxt = fliplr(nxt); end
            p = [p, nxt]; %#ok<AGROW>
        end
    end
end

function parts = simpleLoops(ids)
% split a closed loop that visits a point twice into simple loops (>= 3 points)
    parts = {}; stack = zeros(1, 0);
    for v = reshape(ids, 1, [])
        k = find(stack == v, 1);
        if isempty(k)
            stack(end + 1) = v; %#ok<AGROW>
        else
            parts{end + 1} = stack(k:end); %#ok<AGROW>
            stack = stack(1:k);
        end
    end
    parts{end + 1} = stack;
    parts = parts(cellfun(@numel, parts) >= 3);
end

% -------------------------------------------------------------------------
function Q = clipToPlate(Q, Pl)
% Sutherland-Hodgman: the part of polygon Q inside the convex counterclockwise
% polygon Pl (rows are 2D points)
    m = size(Pl, 1);
    for e = 1:m
        if size(Q, 1) < 3, Q = zeros(0, 2); return; end
        a = Pl(e, :); w = Pl(mod(e, m) + 1, :) - a;
        d = (Q - a) * [-w(2); w(1)] / norm(w);      % >= 0 inside
        k = size(Q, 1); out = zeros(2 * k, 2); o = 0;
        for i = 1:k
            j = mod(i, k) + 1;
            if d(i) >= 0, o = o + 1; out(o, :) = Q(i, :); end
            if (d(i) >= 0) ~= (d(j) >= 0)
                o = o + 1; out(o, :) = cutPoint(Q(i, :), d(i), Q(j, :), d(j));
            end
        end
        Q = out(1:o, :);
    end
end

function x = cutPoint(p, dp, q, dq)
% crossing of segment p-q with the line d = 0, from its lexicographically
% smaller end, so the cells on either side of an edge get the same point
    if p(1) > q(1) || (p(1) == q(1) && p(2) > q(2))
        [p, q, dp, dq] = deal(q, p, dq, dp);
    end
    x = p + dp / (dp - dq) * (q - p);
end

function a = polyArea(Q)
% signed area of a 2D polygon (positive if counterclockwise)
    a = 0.5 * sum(Q(:, 1) .* Q([2:end 1], 2) - Q([2:end 1], 1) .* Q(:, 2));
end

% -------------------------------------------------------------------------
function [V, cellNodes, host] = weldPieces(pieces, host, tol)
% merge the pieces' vertices that agree to the tolerance; drop what degenerates
    V = zeros(0, 2); cellNodes = cell(0, 1);
    if isempty(pieces), host = zeros(0, 1); return; end
    len = cellfun(@(Q) size(Q, 1), pieces);
    [V, ~, id] = uniquetol(vertcat(pieces{:}), tol, 'ByRows', true, 'DataScale', 1);
    ids = mat2cell(id, len, 1);
    keep = cell(numel(ids), 1); hostOut = cell(numel(ids), 1);
    for k = 1:numel(ids)
        c = ids{k};
        c = c([true; diff(c) ~= 0]);
        if numel(c) > 1 && c(end) == c(1), c(end) = []; end
        parts = simpleLoops(c);
        parts = parts(cellfun(@(p) polyArea(V(p, :)) > tol^2, parts));
        keep{k} = reshape(cellfun(@(p) p(:), parts, 'UniformOutput', false), [], 1);
        hostOut{k} = repmat(host(k), numel(parts), 1);
    end
    cellNodes = vertcat(keep{:});
    host = vertcat(hostOut{:});
    used = unique(vertcat(cellNodes{:}));
    map = zeros(size(V, 1), 1); map(used) = 1:numel(used);
    V = V(used, :);
    cellNodes = cellfun(@(c) map(c), cellNodes, 'UniformOutput', false);
end

function G = polygonGrid(V, cellNodes)
% MRST 2D grid of counterclockwise polygons (rows of V are the nodes)
    nc = numel(cellNodes);
    len = cellfun(@numel, cellNodes);
    from = vertcat(cellNodes{:});
    if isempty(from), from = zeros(0, 1); end
    last = cumsum(len); first = last - len + 1;
    nxt = (2:numel(from) + 1)'; nxt(last) = first;
    to = from(nxt);
    owner = rldecode((1:nc)', len);
    [edges, ~, face] = unique(sort([from, to], 2), 'rows');
    nf = size(edges, 1);
    fwd = from < to;                                % runs along the face's node order
    cnt1 = accumarray(face(fwd), 1, [nf 1]); cnt2 = accumarray(face(~fwd), 1, [nf 1]);
    assert(all(cnt1 <= 1 & cnt2 <= 1), 'edfmFractureGrid:overlap', ...
        'Fracture pieces overlap (an edge is used twice in the same direction).');
    N = zeros(nf, 2);
    N(face(fwd), 1) = owner(fwd);
    N(face(~fwd), 2) = owner(~fwd);
    G.nodes = struct('coords', V, 'num', size(V, 1));
    G.faces = struct('nodes', reshape(edges', [], 1), 'nodePos', (1:2:2 * nf + 1)', ...
                     'neighbors', N, 'num', nf);
    G.cells = struct('faces', face, 'facePos', cumsum([1; len]), 'num', nc);
    G.griddim = 2;
    G.type = {'edfmFractureGrid'};
end
