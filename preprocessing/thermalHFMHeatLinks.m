function [Thr, Thf] = thermalHFMHeatLinks(CI, wt, LR1, LR2, LF1, LF2)
%Rock and fluid heat transmissibilities of NNCs from the combined conductivity.
%
% SYNOPSIS:
%   [Thr, Thf] = thermalHFMHeatLinks(CI, wt, LR1, LR2, LF1, LF2)
%
% DESCRIPTION:
%   Each connection conducts with the (weighted) harmonic mean of the COMBINED
%   effective conductivities of its two cells, Lambda = Lambda_R + Lambda_F
%   (HosseiniMehr et al. 2022, Eq. 54), and that conductance is split between
%   the rock and fluid channels in proportion to the channels' conductivities:
%
%       Ttot = CI * H(Lambda_1, Lambda_2)
%       Thr  = Ttot * (LR1 + LR2) / (Lambda_1 + Lambda_2),  Thf = Ttot - Thr
%
%   Averaging the channels separately would give a fracture with porosity 1
%   (no solid) a zero rock channel, and so a conductance well below the rock's.
%   The static preprocessing and the dynamic state functions both call this
%   function, so their heat transmissibilities agree exactly. ADI-safe.
%
% PARAMETERS:
%   CI, wt     - connectivity index and weights per connection (see
%                thermalHFMHarmonicLink)
%   LR1, LR2   - effective rock conductivity, lambda_R * (1 - phi), of the
%                two cells of each connection
%   LF1, LF2   - effective fluid conductivity, lambda_F * phi
%
% SEE ALSO:
%   thermalHFMHarmonicLink, computeThermalNNCTransFracMatrix

    L1 = LR1 + LF1;
    L2 = LR2 + LF2;
    Ttot = thermalHFMHarmonicLink(CI, wt, L1, L2);
    shareR = (LR1 + LR2) ./ (L1 + L2);
    Thr = Ttot .* shareR;
    Thf = Ttot - Thr;
end
