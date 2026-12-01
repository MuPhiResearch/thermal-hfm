function d = pedfmAvgDistance(Gm, cells, normals, points)
%Volume-averaged distance <d> from matrix cells to planes (one plane per row).
%
%   d(r) = (1/V) * integral over cell cells(r) of |(x - points(r,:)) . normals(r,:)| dV
%
%   Integrated EXACTLY over the cell's true shape, which matters for sheared and
%   corner-point cells (sampling the axis-aligned box, as hfm's calcdavg does, is
%   off by up to 73% on a cell with 39-degree pillars). The cell is split into the
%   tetrahedral fan that computeGeometry uses (cell centroid, face centroid, face
%   edge). The distance is linear on a tetrahedron, so a tetrahedron the plane
%   does not cut contributes V * |mean of the vertex distances|; one it cuts is
%   split along the plane into pieces on which the distance keeps its sign.

    cells = double(cells(:));
    n = numel(cells);
    d = zeros(n, 1);
    if n == 0, return; end
    nrm = normals ./ sqrt(sum(normals.^2, 2));
    [uc, ~, iu] = unique(cells);
    fan = cellfun(@(c) tetFan(Gm, c), num2cell(uc), 'UniformOutput', false);
    for r = 1:n
        F = fan{iu(r)};
        s = [(F.X1 - points(r, :)) * nrm(r, :).', (F.X2 - points(r, :)) * nrm(r, :).', ...
             (F.X3 - points(r, :)) * nrm(r, :).', (F.X4 - points(r, :)) * nrm(r, :).'];
        neg = s < 0;
        cut = any(neg, 2) & ~all(neg, 2);
        I = sum(F.V(~cut) .* abs(mean(s(~cut, :), 2)));
        for t = find(cut).'
            I = I + absIntegral([F.X1(t, :); F.X2(t, :); F.X3(t, :); F.X4(t, :)], s(t, :), F.V(t));
        end
        d(r) = I / sum(F.V);
    end
end

function F = tetFan(Gm, c)
% tetrahedra (cell centroid, face centroid, edge) covering cell c
    xc = Gm.cells.centroids(c, :);
    faces = Gm.cells.faces(Gm.cells.facePos(c):Gm.cells.facePos(c+1) - 1, 1);
    X3 = zeros(0, 3); X4 = zeros(0, 3); X2 = zeros(0, 3);
    for f = faces.'
        nn = Gm.faces.nodes(Gm.faces.nodePos(f):Gm.faces.nodePos(f+1) - 1);
        A = Gm.nodes.coords(nn, :); B = A([2:end 1], :);
        X3 = [X3; A]; X4 = [X4; B]; %#ok<AGROW>
        X2 = [X2; repmat(Gm.faces.centroids(f, :), size(A, 1), 1)]; %#ok<AGROW>
    end
    X1 = repmat(xc, size(X2, 1), 1);
    V = abs(dot(X2 - X1, cross(X3 - X1, X4 - X1, 2), 2)) / 6;
    keep = V > 0;
    F = struct('X1', X1(keep, :), 'X2', X2(keep, :), 'X3', X3(keep, :), 'X4', X4(keep, :), 'V', V(keep));
end

function I = absIntegral(X, s, V)
% exact integral of |s| over a tetrahedron (vertices X, vertex values s, volume V)
% where s changes sign: int|s| = int s - 2 * int over {s < 0} of s.
    neg = s < 0; nn = sum(neg);
    total = V * mean(s);
    if nn == 1 || nn == 3
        % one vertex alone on its side: that corner is a smaller tetrahedron
        a = find(neg == (nn == 1));                      % the lone vertex
        o = setdiff(1:4, a);
        t = s(a) ./ (s(a) - s(o));                       % edge fractions to the plane
        corner = V * prod(t) * s(a) / 4;                 % int of s over the corner
        if nn == 1
            I = total - 2 * corner;                      % corner is the negative part
        else
            I = 2 * corner - total;                      % corner is the positive part
        end
    else
        % two and two: the negative part is a triangular prism (a, b + four
        % edge points), split into three tetrahedra on which s <= 0
        ab = find(neg); cd = find(~neg);
        p = @(i, j) X(i, :) + s(i) / (s(i) - s(j)) * (X(j, :) - X(i, :));
        A1 = X(ab(1), :); B1 = p(ab(1), cd(1)); C1 = p(ab(1), cd(2));
        A2 = X(ab(2), :); B2 = p(ab(2), cd(1)); C2 = p(ab(2), cd(2));
        sa = s(ab(1)); sb = s(ab(2));
        T = {A1, B1, C1, A2, sa + sb; ...                % vertex values: a, 0, 0, b
             B1, C1, A2, B2, sb; ...                     % 0, 0, b, 0
             C1, A2, B2, C2, sb};                        % 0, b, 0, 0
        negInt = 0;
        for k = 1:3
            vol = abs(dot(T{k, 2} - T{k, 1}, cross(T{k, 3} - T{k, 1}, T{k, 4} - T{k, 1}))) / 6;
            negInt = negInt + vol * T{k, 5} / 4;
        end
        I = total - 2 * negInt;
    end
end
