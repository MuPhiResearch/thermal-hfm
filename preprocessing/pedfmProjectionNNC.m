function [G, report] = pedfmProjectionNNC(G, varargin)
%Projection-based EDFM (pEDFM) connections in the original formulation.
%
% SYNOPSIS:
%   G           = pedfmProjectionNNC(G)
%   [G, report] = pedfmProjectionNNC(G, 'sealed', sealed, 'Tolerance', tol)
%
% DESCRIPTION:
%   Call once the fracture grid and the fracture-matrix NNCs exist, and after
%   the fracture-fracture NNCs if there are any:
%       edfmFractureGrid -> fracturematrixShaleNNC3D -> edfmFracFracNNC
%       -> pedfmProjectionNNC -> computeThermalNNCTransFracMatrix
%   (on Cartesian grids EDFMshalegrid and fracturefractureShaleNNCs3D work too).
%
%   The connections follow Tene et al. (2017, Eq. 10), with the generic choice
%   of projection interfaces and the alpha = 1 rule of HosseiniMehr et al.
%   (2022, Sec. 5):
%
%   1. Host links. A fracture cell f lying inside matrix cell i is connected to i
%      over its ONE-sided area (the far side is carried by the projections):
%          T_if = K_h(k_i, k_f) * A_if / <d>_if
%   2. Projection links. For every face of i whose neighbour j has its centroid
%      across the fracture PLATE (the plate crosses the segment joining the two
%      cell centroids), f is connected to j:
%          T_jf = K_h(k_j, k_f) * A_if * |n_face . n_f| / <d>_jf,
%      and the matrix-matrix connection through that face is removed (alpha = 1).
%   3. Seal priority (optional, beyond the papers; off unless fractures are
%      flagged with 'sealed'): on a face crossed by a flagged seal, the projected
%      links of OTHER fractures carry no flow. Without it, an open fracture
%      sharing matrix cells with a seal carries flow straight across the seal
%      (76-106% of the unfractured flow in a test with a domain-wide seal). The
%      seal's own links keep their flow (K_h * CI), so a flagged fracture with
%      k_f close to k_m still behaves like the matrix, and every link keeps its
%      geometric connectivity, so heat still conducts.
%
%   <d> is the volume-averaged distance from a matrix cell to the fracture plane
%   and K_h(a, b) = 2/(1/a + 1/b). Heat conduction uses the same connectivity
%   with harmonically averaged effective conductivities
%   (computeThermalNNCTransFracMatrix).
%
%   Fractures lying ON matrix faces ('fracmat boundary' rows) keep their two
%   one-sided links; the face itself is reduced by the fracture area, as in DFM
%   (transmultEDFM).
%
% OPTIONAL PARAMETERS:
%   'sealed'    - logical per fracture plane (index as in fracplanes) marking
%                 the seals for seal priority. Default: none, i.e. the original
%                 formulation without seal priority.
%   'Tolerance' - geometric tolerance [m] (default 1e-6 times the domain size).
%
% RETURNS:
%   G with G.nnc rows for the projected links appended (type 'fracpmat'), the
%   fracture-matrix rows recomputed, and per row:
%     G.nnc.CI      geometric connectivity index [m]
%     G.nnc.wt      [n x 2] weights of the link between the row's two cells
%                   (ones: harmonic mean; see thermalHFMHarmonicLink)
%     G.nnc.noflow  true where seal priority removes the flow
%     G.nnc.face    matrix face of a projected row (0 otherwise)
%   and G.nnc.pFaces (faces crossed by a fracture, alpha = 1),
%   G.nnc.sealFaces (faces crossed by a flagged seal; empty without flags).
%   report: counts.
%
% SEE ALSO:
%   computeThermalNNCTransFracMatrix, GeothermalHFMModel

    assert(isfield(G, 'nnc') && isfield(G.nnc, 'cells') && isfield(G, 'FracGrid'), ...
        'pedfmProjectionNNC:input', 'Run the fracture gridding and fracture-matrix NNCs first.');
    if isfield(G.nnc, 'pMMneighs') || any(strcmp(G.nnc.type(:), 'fracpmat'))
        error('pedfmProjectionNNC:shaleProjection', ...
            ['G already carries projected connections from pMatFracNNCs3D. thermal-hfm 1.0.2 ', ...
             'builds the projection itself; start again from the fracture-matrix NNCs.']);
    end
    Gm = G.Matrix;
    span = max(Gm.nodes.coords) - min(Gm.nodes.coords);
    opt = struct('sealed', [], 'Tolerance', 1e-6 * max(span));
    opt = merge_options(opt, varargin{:});

    nm   = Gm.cells.num;
    k    = G.rock.perm(:, 1);
    link = @(ci, a, b) thermalHFMHarmonicLink(ci, ones(numel(ci), 2), a, b);   % K_h * CI
    n0   = size(G.nnc.cells, 1);
    type = G.nnc.type(:);

    % --- fracture plates: plane and polygon for every fracture cell ---------
    [plateOf, plates] = fracturePlates(G);
    plateNormal = vertcat(plates.normal); platePoint = vertcat(plates.point);
    isSealedCell = sealedCells(G, plateOf, plates, opt.sealed);

    % --- fracture-matrix rows: one-sided connectivity, harmonic averaging ---
    CI   = zeros(n0, 1);
    wt   = ones(n0, 2);
    fm   = find(strncmp(type, 'fracmat', 7));
    c    = double(G.nnc.cells(fm, :));
    pl   = plateOf(c(:, 2));
    dAvg = pedfmAvgDistance(Gm, c(:, 1), plateNormal(pl, :), platePoint(pl, :));
    CI(fm) = G.nnc.area(fm) ./ dAvg;
    T = G.nnc.T(:);
    assert(numel(T) == n0, 'pedfmProjectionNNC:misaligned', ...
        'G.nnc.T has %d entries for %d NNC rows.', numel(T), n0);
    T(fm) = link(CI(fm), k(c(:, 1)), k(c(:, 2)));

    % --- fracture-fracture rows: T = Ti*Tj/(Ti + Tj) with Ti = k_i*c_i. With the
    % half connectivities c_i from edfmFracFracNNC this is the weighted link
    % with CI = c1*c2/(c1 + c2) and weights [c2 c1]/(c1 + c2), exact for heat
    % and diffusion too; rows from fracturefractureShaleNNCs3D keep their T and
    % get CI = T / K_h(k1, k2).
    ff = find(strcmp(type, 'fracfrac'));
    if ~isempty(ff)
        cf = double(G.nnc.cells(ff, :));
        h = nan(numel(ff), 2);
        if isfield(G.nnc, 'halfCI'), h = G.nnc.halfCI(ff, :); end
        geo = all(isfinite(h), 2);
        c1 = h(geo, 1); c2 = h(geo, 2); r = ff(geo);
        CI(r) = c1 .* c2 ./ (c1 + c2);
        wt(r, :) = [c2, c1] ./ (c1 + c2);
        T(r) = thermalHFMHarmonicLink(CI(r), wt(r, :), k(cf(geo, 1)), k(cf(geo, 2)));
        r = ff(~geo);
        CI(r) = T(r) ./ link(ones(numel(r), 1), k(cf(~geo, 1)), k(cf(~geo, 2)));
    end

    % --- projections (interior fracture cells only) --------------------------
    hostRows = find(strcmp(type, 'fracmat interior'));
    hc  = double(G.nnc.cells(hostRows, 1));
    fc  = double(G.nnc.cells(hostRows, 2));
    xc  = Gm.cells.centroids;
    nb  = double(Gm.faces.neighbors);
    fpos = Gm.cells.facePos; cfaces = Gm.cells.faces(:, 1);
    P   = zeros(0, 4);              % [neighbour, fracture cell, face, host row]
    for r = 1:numel(hostRows)
        i = hc(r); f = fc(r); pp = plates(plateOf(f));
        faces = cfaces(fpos(i):fpos(i+1) - 1);
        for fa = faces(:)'
            j = nb(fa, 1) + nb(fa, 2) - i;
            if nb(fa, 1) == 0 || nb(fa, 2) == 0 || j < 1 || j > nm, continue; end
            if segmentCrossesPlate(xc(i, :), xc(j, :), pp, opt.Tolerance)
                P(end+1, :) = [j, f, fa, hostRows(r)]; %#ok<AGROW>
            end
        end
    end
    nP = size(P, 1);
    pFaces = unique(P(:, 3));
    sealFaces = unique(P(isSealedCell(P(:, 2)), 3));

    % --- projected connectivity ----------------------------------------------
    npl   = plateNormal(plateOf(P(:, 2)), :);
    ppt   = platePoint(plateOf(P(:, 2)), :);
    Ahost = reshape(G.nnc.area(P(:, 4)), [], 1);
    nface = Gm.faces.normals(P(:, 3), :) ./ Gm.faces.areas(P(:, 3));
    Aproj = Ahost .* abs(sum(nface .* npl, 2));
    dProj = pedfmAvgDistance(Gm, P(:, 1), npl, ppt);
    CIp   = Aproj ./ dProj;
    % seal priority: other fractures' links through a flagged seal's faces
    noflowP = ismember(P(:, 3), sealFaces) & ~isSealedCell(P(:, 2));
    Tp    = link(CIp, k(P(:, 1)), k(P(:, 2)));
    Tp(noflowP) = 0;

    % --- append, aligned ---------------------------------------------------------
    G.nnc.cells  = [G.nnc.cells; P(:, 1:2)];
    G.nnc.T      = [T; Tp];
    G.nnc.type   = [type; repmat({'fracpmat'}, nP, 1)];
    G.nnc.area   = [G.nnc.area(:); Aproj];
    if isfield(G.nnc, 'normal'),     G.nnc.normal     = [G.nnc.normal; npl]; end
    if isfield(G.nnc, 'planepoint'), G.nnc.planepoint = [G.nnc.planepoint; ppt]; end
    G.nnc.CI     = [CI; CIp];
    G.nnc.wt     = [wt; ones(nP, 2)];
    G.nnc.noflow = [false(n0, 1); noflowP];
    G.nnc.face   = [zeros(n0, 1); P(:, 3)];
    G.nnc.pFaces = pFaces;
    G.nnc.sealFaces = sealFaces;
    fl = {'T', 'type', 'area', 'CI', 'wt', 'noflow', 'face'};
    if isfield(G.nnc, 'halfCI')
        G.nnc.halfCI = [G.nnc.halfCI; nan(nP, 2)];
        fl{end + 1} = 'halfCI';
    end

    n = size(G.nnc.cells, 1);
    for q = 1:numel(fl)
        assert(size(G.nnc.(fl{q}), 1) == n, 'pedfmProjectionNNC:align', 'G.nnc.%s is not row-aligned.', fl{q});
    end
    report = struct('nHost', numel(hostRows), 'nProjected', nP, 'nCrossedFaces', numel(pFaces), ...
                    'nSealFaces', numel(sealFaces), 'nNoFlowLinks', sum(noflowP));
end

% -------------------------------------------------------------------------
function [plateOf, plates] = fracturePlates(G)
% plate (polygon, unit normal, point) of every fracture cell's fracture
    fn = fieldnames(G.FracGrid);
    plateOf = zeros(G.cells.num, 1);
    plates = struct('poly', {}, 'normal', {}, 'point', {}, 'plane', {});
    for q = 1:numel(fn)
        F = G.FracGrid.(fn{q});
        V = F.points;
        nrm = newellNormal(V);
        plates(q) = struct('poly', V, 'normal', nrm, 'point', mean(V, 1), 'plane', F.fracplanenumber);
        plateOf(F.cells.start:F.cells.start + F.cells.num - 1) = q;
    end
end

function s = sealedCells(G, plateOf, plates, sealed)
% seal-priority flag per fracture cell (none unless fractures are flagged)
    s = false(G.cells.num, 1);
    if isempty(sealed), return; end
    isF = plateOf > 0;
    pl = [plates.plane];
    assert(numel(sealed) >= max(pl), 'pedfmProjectionNNC:sealed', ...
        '''sealed'' needs one flag per fracture plane (%d given, plane %d used).', numel(sealed), max(pl));
    s(isF) = logical(sealed(pl(plateOf(isF))));
end

function hit = segmentCrossesPlate(a, b, pp, tol)
% does the fracture plate (convex polygon) cross the segment a-b?
% Half-open sides: a point on the plane counts as the positive side, so a plate
% through a cell centroid closes exactly one of that cell's opposite faces.
    da = (a - pp.point) * pp.normal'; db = (b - pp.point) * pp.normal';
    if abs(da) < tol, da = 0; end
    if abs(db) < tol, db = 0; end
    if (da >= 0) == (db >= 0)
        hit = false; return
    end
    t = da / (da - db);
    q = a + t * (b - a);
    % Strictly inside the plate: a crossing point on (or within tol of) the
    % plate's edge does not count, so a fracture whose edge runs exactly
    % through a row of cell centroids does not close that row's faces.
    V = pp.poly; m = size(V, 1); dEdge = zeros(m, 1);
    for e = 1:m
        w = V(mod(e, m) + 1, :) - V(e, :);
        dEdge(e) = dot(cross(w, q - V(e, :)), pp.normal) / norm(w);
    end
    hit = all(dEdge > tol) || all(dEdge < -tol);
end
