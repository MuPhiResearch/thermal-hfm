function n = newellNormal(V)
%Unit normal of a planar polygon (Newell's method; rows of V are its vertices
%in order). Points to the side from which the vertices run counterclockwise.
    W = V([2:end 1], :);
    n = [sum((V(:, 2) - W(:, 2)) .* (V(:, 3) + W(:, 3))), ...
         sum((V(:, 3) - W(:, 3)) .* (V(:, 1) + W(:, 1))), ...
         sum((V(:, 1) - W(:, 1)) .* (V(:, 2) + W(:, 2)))];
    n = n / norm(n);
end
