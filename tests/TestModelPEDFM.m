classdef TestModelPEDFM < matlab.unittest.TestCase
%TESTMODELPEDFM  GeothermalHFMModel on pedfmProjectionNNC grids.

    properties
        grid
        fluid
    end

    methods (TestClassSetup)
        function build(tc)
            thermalHFMTestUtils.loadModules();
            U = thermalHFMTestUtils;
            fr = [U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], 1*nano*darcy), ...
                  U.plate([35 25 5; 35 25 45; 85 75 45; 85 75 5], 10000*darcy, 'poro', 0.5)];
            G = U.buildPEDFM([10 10 5], [100 100 50], fr);
            G.rock = addThermalRockProps(G.rock, 'lambdaR', 2.0, 'rhoR', 2700, 'CpR', 880);
            fl = initSimpleADIFluid('phases', 'W', 'mu', 1e-3, 'rho', 1000, 'pRef', 100*barsa, 'c', 0, 'cR', 0);
            tc.fluid = addThermalFluidProps(fl, 'Cp', 4200, 'lambdaF', 0.6, 'useEOS', true);
            tc.grid = computeThermalNNCTransFracMatrix(G, G.rock, tc.fluid);
        end
    end

    methods (Test)
        function autoDetectsPEDFM(tc)
            model = GeothermalHFMModel(tc.grid, tc.grid.rock, tc.fluid);
            tc.verifyEqual(model.resolveFractureMethod(tc.grid), 'pedfm');
        end

        function operatorsMatchTheGrid(tc)
            G = tc.grid;
            model = GeothermalHFMModel(G, G.rock, tc.fluid, 'fractureMethod', 'pedfm');
            mult = pedfmFaceMultiplier(G, model.edfmTolerance);
            Tf = getFaceTransmissibility(G, G.rock) .* mult;
            in = all(G.faces.neighbors > 0, 2);
            tc.verifyEqual(model.operators.T, [Tf(in); G.nnc.T(:)], 'RelTol', 1e-12);
            tc.verifyEqual(model.operators.Thr(end - numel(G.nnc.T) + 1:end), G.nnc.transHr, 'RelTol', 1e-12);
            tc.verifyTrue(all(model.operators.T_all(G.nnc.pFaces) == 0));
        end

        function faceMultiplierScalesFlowOnly(tc)
            % e.g. fault multipliers: the flow transmissibility of the chosen
            % faces is scaled, heat conduction is not
            G = tc.grid; nmf = G.Matrix.faces.num;
            m = ones(nmf, 1); sel = find(all(G.Matrix.faces.neighbors > 0, 2), 40); m(sel) = 0.1;
            base = GeothermalHFMModel(G, G.rock, tc.fluid);
            mod1 = GeothermalHFMModel(G, G.rock, tc.fluid, 'faceMultiplier', m);
            tc.verifyEqual(mod1.resolveFractureMethod(G), 'pedfm');
            tc.verifyEqual(mod1.operators.T_all(sel), 0.1 * base.operators.T_all(sel), 'RelTol', 1e-12);
            rest = setdiff(1:G.faces.num, sel);
            tc.verifyEqual(mod1.operators.T_all(rest), base.operators.T_all(rest), 'RelTol', 1e-12);
            tc.verifyEqual(mod1.operators.Thr, base.operators.Thr, 'RelTol', 1e-12);
            tc.verifyEqual(mod1.operators.Thf, base.operators.Thf, 'RelTol', 1e-12);
            tc.verifyError(@() GeothermalHFMModel(G, G.rock, tc.fluid, 'faceMultiplier', ones(5, 1)), ...
                'GeothermalHFMModel:faceMultiplier');
        end

        function rejectsShaleProjection(tc)
            U = thermalHFMTestUtils;
            fr = U.plate([20 15 5; 20 15 45; 75 70 45; 75 70 5], 1*nano*darcy);
            G = U.buildPEDFM([10 10 5], [100 100 50], fr, 'projection', false);
            evalc('Gs = pMatFracNNCs3D(G, 1e-3);');
            tc.verifyError(@() pedfmProjectionNNC(Gs), 'pedfmProjectionNNC:shaleProjection');
            Gs.rock = addThermalRockProps(Gs.rock, 'lambdaR', 2.0, 'rhoR', 2700, 'CpR', 880);
            tc.verifyError(@() computeThermalNNCTransFracMatrix(Gs, Gs.rock, tc.fluid), ...
                'thermal_edfm:unsupportedProjection');
        end

        function shortSimulationRuns(tc)
            G = tc.grid; K0 = 273.15; pRef = 100*barsa;
            model = GeothermalHFMModel(G, G.rock, tc.fluid);
            model.stepFunctionIsLinear = true;
            model.minimumTemperature = K0; model.maximumTemperature = K0 + 200;
            state0 = initResSol(G, pRef, 1); state0.T = (K0 + 20) * ones(G.cells.num, 1);
            faces = boundaryFaces(G); fc = G.faces.centroids(faces, :);
            wf = faces(abs(fc(:, 1)) < 1e-6); ef = faces(abs(fc(:, 1) - 100) < 1e-6);
            bc = addBC([], wf, 'flux', 1e-4); bc = addBC(bc, ef, 'pressure', pRef);
            bc = addThermalBCProps(bc, 'T', [repmat(K0 + 100, numel(wf), 1); nan(numel(ef), 1)], ...
                                       'Hflux', [nan(numel(wf), 1); zeros(numel(ef), 1)]);
            schedule = simpleSchedule(repmat(30*day, 3, 1), 'bc', bc);
            [~, states] = simulateScheduleAD(state0, model, schedule, 'Verbose', false);
            T = states{end}.T;
            tc.verifyTrue(all(isfinite(T)));
            tc.verifyGreaterThan(min(T), K0 + 20 - 1e-6);
            tc.verifyLessThan(max(T), K0 + 100 + 1e-6);
        end
    end
end
