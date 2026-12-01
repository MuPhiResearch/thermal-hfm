function d = pedfmAvgDistance(Gm, cells, normals, points)
%Volume-averaged distance <d> from matrix cells to planes (one plane per row).
%
%   d(r) = (1/V) * integral over cell cells(r) of |(x - points(r,:)) . normals(r,:)| dV
%
%   Midpoint rule on a 10x10x10 lattice over the cell's axis-aligned box, which is
%   exact for Cartesian cells (and the sampling hfm's calcdavg uses).

    cells = double(cells(:));
    n = numel(cells);
    d = zeros(n, 1);
    if n == 0, return; end
    [uc, ~, iu] = unique(cells);
    [cn, cpos] = gridCellNodes(Gm, uc);
    lo = zeros(numel(uc), 3); hi = lo;
    for q = 1:numel(uc)
        X = Gm.nodes.coords(cn(cpos(q):cpos(q+1) - 1), :);
        lo(q, :) = min(X, [], 1); hi(q, :) = max(X, [], 1);
    end
    m = 10; s = ((1:m) - 0.5) / m;
    [a, b, c] = ndgrid(s, s, s); U = [a(:) b(:) c(:)];
    nrm = normals ./ sqrt(sum(normals.^2, 2));
    chunk = 4096;
    for r0 = 1:chunk:n
        r = r0:min(n, r0 + chunk - 1);
        L = lo(iu(r), :); H = hi(iu(r), :);
        base = sum((L - points(r, :)) .* nrm(r, :), 2);          % distance at the box corner
        coef = (H - L) .* nrm(r, :);                              % per-axis increments
        D = base.' + U * coef.';                                  % 1000 x numel(r)
        d(r) = mean(abs(D), 1).';
    end
end
