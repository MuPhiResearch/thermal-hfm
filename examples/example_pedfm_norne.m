%% Example: EDFM vs pEDFM on a faulted corner-point grid (Norne field)
% A geothermal doublet in a sector of the Norne field model, with discrete
% fractures that cross the sector's faults, simulated with EDFM and pEDFM.
%
% Norne (Equinor and partners, released through OPM) comes with MRST's
% dataset manager: getDatasetPath('norne') downloads it (3 MB) on first use.
% The fracture preprocessing works directly on the corner-point grid:
%
%   edfmFractureGrid -> fracturematrixShaleNNC3D -> edfmFracFracNNC
%   -> pedfmProjectionNNC -> computeThermalNNCTransFracMatrix
%
% Setup:
%   - Sector I = 12-26, J = 25-45, all 22 layers (about 6,000 active
%     cells). Set useSector = false for the whole field (45,000 cells,
%     much slower).
%   - Rock from the deck: PERMX (used in all directions) and porosity.
%   - Three vertical fractures: two conduits (100 D) and a sealing barrier
%     (1 nD) that crosses one of them, flagged for seal priority. The
%     fractures are vertical rectangles through the whole reservoir
%     thickness; the parts outside the active cells are dropped.
%   - Reservoir at 90 degC; 25 degC water injected at 80 l/s, about 0.75 km
%     from a producer at fixed bottom-hole pressure, with the barrier between
%     them; 30 years; no gravity.

clc; clear; close all;
mrstModule add hfm shale geothermal thermal-hfm ad-core ad-props deckformat
gravity reset off
useSector = true;

%% 1. Corner-point grid and rock
grdecl = readGRDECL(fullfile(getDatasetPath('norne'), 'NORNE.GRDECL'));
grdecl = convertInputUnits(grdecl, getUnitSystem('METRIC'));
if useSector
    grdecl = cutGrdecl(grdecl, [12 26; 25 45; 1 22]);
end
G = processGRDECL(grdecl);
[~, ix] = max(arrayfun(@(g) g.cells.num, G));    % largest connected part
G = computeGeometry(G(ix));
rock = grdecl2Rock(grdecl, G.cells.indexMap);
perm = max(rock.perm(:, 1), 0.1*milli*darcy);    % the EDFM chain takes one permeability
poro = max(rock.poro, 0.05);
G.rock = makeShaleRock(G, perm, poro);
fprintf('Norne %s: %d cells, %d fault faces\n', ...
    ifelse(useSector, 'sector', 'field'), G.cells.num, nnz(G.faces.tag > 0));

%% 2. Fractures, placed relative to the grid's extent
lo = min(G.nodes.coords); hi = max(G.nodes.coords);
at = @(fx, fy) lo(1:2) + [fx fy] .* (hi(1:2) - lo(1:2));
vertical = @(a, b) [a lo(3); b lo(3); b hi(3); a hi(3)];
fracplanes = struct( ...
    'points',   {vertical(at(0.15, 0.30), at(0.85, 0.70)), ...   % conduit 1
                 vertical(at(0.20, 0.75), at(0.75, 0.20)), ...   % conduit 2
                 vertical(at(0.55, 0.85), at(0.60, 0.15))}, ...  % barrier
    'aperture', {0.005, 0.005, 0.005}, ...
    'perm',     {100*darcy, 100*darcy, 1*nano*darcy}, ...
    'poro',     {0.5, 0.5, 0.1});
sealed = [false false true];

%% 3. Fracture grids and connections (EDFM)
tol = 1e-2;
warning('off', 'edfmFractureGrid:partial');      % plates reach beyond the reservoir
[G, fracplanes, rep] = edfmFractureGrid(G, fracplanes, 'Tolerance', tol);
for k = 1:numel(rep)
    fprintf(['  fracture %d: %4d cells, %5.1f%% of the plate inside the reservoir, ', ...
             '%d part(s), %d open cut(s)\n'], ...
        k, rep(k).cells, 100 * rep(k).coverage, rep(k).components, rep(k).openCuts);
end
G = fracturematrixShaleNNC3D(G, tol);
[G, fracplanes, ffrep] = edfmFracFracNNC(G, fracplanes, 'Tolerance', tol);
fprintf('  %d fracture-fracture connections over %.0f m of intersection\n', ...
    ffrep.connections, ffrep.length);
G_edfm = G;

%% 4. pEDFM projection (original formulation; seal priority for the barrier)
[G_pedfm, prep] = pedfmProjectionNNC(G, 'sealed', sealed, 'Tolerance', tol);
fprintf('  pEDFM: %d projected links on %d matrix faces (%d closed by the seal)\n', ...
    prep.nProjected, prep.nCrossedFaces, prep.nSealFaces);

%% 5. Fluid, wells and schedule
K0 = 273.15; T0 = K0 + 90; Tinj = K0 + 25; pRef = 250*barsa;
fluid = initSimpleADIFluid('phases', 'W', 'mu', 3e-4, 'rho', 1000, 'pRef', pRef, ...
                           'c', 4.5e-10, 'cR', 0);
fluid = addThermalFluidProps(fluid, 'Cp', 4200, 'lambdaF', 0.6, 'useEOS', true);
thermalRock = @(r) addThermalRockProps(r, 'lambdaR', 2.5, 'rhoR', 2650, 'CpR', 900);

% wells: all active layers of the columns nearest two points of the sector
nm = G.Matrix.cells.num;
col = G.Matrix.cells.indexMap;
[ci, cj] = ind2sub(G.Matrix.cartDims, col);
column = @(p) find(ci == ci(nearest(G, p)) & cj == cj(nearest(G, p)));
injCells = column(at(0.35, 0.50)); prdCells = column(at(0.70, 0.50));
W = addWell([], G, G.rock, injCells, 'type', 'rate', 'val', 80e-3, 'radius', 0.1, ...
            'comp_i', 1, 'name', 'INJ');
W = addWell(W,  G, G.rock, prdCells, 'type', 'bhp', 'val', pRef - 20*barsa, ...
            'radius', 0.1, 'comp_i', 1, 'name', 'PRD');
W = addThermalWellProps(W, G, thermalRock(G.rock), fluid, 'T', Tinj);
dt = rampupTimesteps(30*year, 180*day);

%% 6. Simulate EDFM and pEDFM
methods = {'edfm', G_edfm; 'pedfm', G_pedfm};
Tprod = zeros(numel(dt), 2); states = cell(1, 2);
for m = 1:2
    Gx = methods{m, 2};
    Gx.rock = thermalRock(Gx.rock);
    Gx = computeThermalNNCTransFracMatrix(Gx, Gx.rock, fluid, 'pRef', pRef, 'TRef', T0);
    model = GeothermalHFMModel(Gx, Gx.rock, fluid, 'fractureMethod', methods{m, 1});
    model.minimumTemperature = K0; model.maximumTemperature = K0 + 200;
    state0 = initResSol(Gx, pRef, 1); state0.T = T0 * ones(Gx.cells.num, 1);
    t0 = tic;
    [ws, states{m}] = simulateScheduleAD(state0, model, simpleSchedule(dt, 'W', W), ...
        'LinearSolver', BackslashSolverAD('applyLeftDiagonalScaling', true));
    Tprod(:, m) = cellfun(@(w) w(2).T, ws) - K0;
    tb = find(Tprod(:, m) < 90 - 5, 1);
    if isempty(tb), tb = 'not within 30 years'; else, tb = sprintf('after %.1f years', sum(dt(1:tb)) / year); end
    fprintf('%-5s: %.0f s; producer at %.1f degC after 30 years; 5 degC cooler %s\n', ...
        upper(methods{m, 1}), toc(t0), Tprod(end, m), tb);
end

%% 7. Plots
t = cumsum(dt) / year;
figure('Name', 'Norne sector: producer temperature');
plot(t, Tprod(:, 1), 'b-', t, Tprod(:, 2), 'r--', 'LineWidth', 2);
xlabel('Time [years]'); ylabel('Producer temperature [degC]'); grid on
legend('EDFM', 'pEDFM', 'Location', 'southwest');

figure('Name', 'Norne sector: fractures and final temperature (pEDFM)');
plotCellData(G_pedfm, states{2}{end}.T(1:nm) - K0, 1:nm, 'EdgeAlpha', 0.05);
hold on
cmap = lines(numel(fracplanes));
for k = 1:numel(fracplanes)
    F = G_pedfm.FracGrid.(sprintf('Frac%d', k));
    plotGrid(G_pedfm, F.cells.start + (0:F.cells.num - 1), 'FaceColor', cmap(k, :), 'EdgeAlpha', 0.2);
end
set(gca, 'ZDir', 'reverse'); view(-30, 45); axis tight; colorbar
title('pEDFM: final temperature [degC], fractures in colour');

%% Helpers
function c = nearest(G, p)
% matrix cell whose centroid is nearest (in plan view) to the point p
    d = sum((G.Matrix.cells.centroids(:, 1:2) - p).^2, 2);
    [~, c] = min(d);
end

function v = ifelse(c, a, b)
    if c, v = a; else, v = b; end
end
