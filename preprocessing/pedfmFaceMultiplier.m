function mult = pedfmFaceMultiplier(G, tol)
%Transmissibility multiplier per face for EDFM/pEDFM grids.
%
% SYNOPSIS:
%   mult = pedfmFaceMultiplier(G, tol)
%
% DESCRIPTION:
%   transmultEDFM's area reduction for fractures lying on matrix faces, times
%   zero on every matrix face that pedfmProjectionNNC marked as crossed
%   (G.nnc.pFaces, alpha = 1). The same multiplier applies to flow, heat
%   conduction and molecular diffusion, so the three share one connection list.
%
% SEE ALSO:
%   pedfmProjectionNNC, transmultEDFM

    mult = transmultEDFM(G, tol);
    if isfield(G, 'nnc') && isfield(G.nnc, 'pFaces') && ~isempty(G.nnc.pFaces)
        mult(G.nnc.pFaces) = 0;
    end
end
