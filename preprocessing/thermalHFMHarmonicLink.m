function T = thermalHFMHarmonicLink(CI, wt, a1, a2)
%Weighted harmonic connection T = CI * (w1+w2) / (w1/a1 + w2/a2), in product form.
%
% SYNOPSIS:
%   T = thermalHFMHarmonicLink(CI, wt, a1, a2)
%
% DESCRIPTION:
%   Written as CI * (w1+w2) * a1 * a2 / (w1*a2 + w2*a1), which is identical for
%   positive a1, a2 and stays finite (zero) when a property vanishes on one or
%   both sides, e.g. the rock conductivity of a fracture with porosity 1. Works
%   with ADI objects; the static preprocessing and the dynamic state functions
%   use this same function so their transmissibilities agree exactly.
%
% PARAMETERS:
%   CI     - connectivity index per connection
%   wt     - [n x 2] weights (ones: harmonic mean)
%   a1, a2 - property (permeability, effective conductivity, diffusivity) of
%            the two cells of each connection

    w1 = wt(:, 1); w2 = wt(:, 2);
    den = w1 .* a2 + w2 .* a1;
    dv  = value(den);
    T   = CI .* (w1 + w2) .* a1 .* a2 ./ (den + double(dv == 0));
end
