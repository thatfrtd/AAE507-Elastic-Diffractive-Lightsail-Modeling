function [T, E] = RUN_flexible_mesh_convergence(fitFiles, nList, reuseExisting)
% RUN_FLEXIBLE_MESH_CONVERGENCE - Evaluate mesh convergence of elastic equilibrium solutions.
% Compares displacement, force and torque across successive mesh levels
% at 1 AU and at the reflective sub-L1 equilibrium radius.
%
% Inputs:
%     fitFiles      - Paths to the three Hermite force MAT files.
%     nList         - At least two distinct even mesh levels (default:
%                     [4 10 14 20 28]).
%     reuseExisting - Reuse compatible saved solutions (default: true).
%                     Set false to recompute each mesh level.
%
% Outputs:
%     T - Table of physical quantities for each mesh and optical model.
%     E - Table of adjacent-mesh differences and convergence checks.
%
% The finer mesh provides the reference for each comparison, not an exact
% solution. Tables, MAT data and convergence figures are saved to disk.

    %% Inputs and defaults
    if nargin < 2 || isempty(nList)
        nList = [4 10 14 20 28];
    end
    if nargin < 3
        reuseExisting = true;
    end
    validateattributes(nList, {'numeric'}, ...
        {'real', 'finite', 'vector', 'integer', '>=', 2});
    validateattributes(reuseExisting, {'logical', 'numeric'}, {'scalar', 'binary'});
    nList = unique(nList(:).');
    assert(numel(nList) >= 2 && all(nList >= 2 & mod(nList, 2) == 0), ...
        'Need at least two even mesh levels.');
    fitFiles = string(fitFiles(:));
    assert(numel(fitFiles) == 3 && all(isfile(fitFiles)), 'Provide all three surrogate paths.');
    ids = strings(4, 1);
    ids(1) = "Reflective";
    for j = 1:3
        [~, id] = fileparts(fitFiles(j));
        ids(j + 1) = string(id);
    end
    assert(numel(unique(ids)) == 4, 'Surrogate names must be distinct.');
    sc = ["1AU"; "subL1"];

    %% Result paths and figure settings
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(root));
    base = fullfile(root, 'FlexibleEquilibriumResults', 'v1_3_corrected');
    dest = fullfile(base, 'MeshConvergence');
    if ~isfolder(dest)
        mkdir(dest);
    end
    T = table();
    oldVis = get(groot, 'DefaultFigureVisible');
    restore = onCleanup(@()set(groot, 'DefaultFigureVisible', oldVis));  %#ok<NASGU>
    set(groot, 'DefaultFigureVisible', 'off');

    %% Evaluate or reuse the corrected solution at each mesh
    for n = nList
        file = fullfile(base, sprintf('n%d', n), 'elastic_equilibrium_results.mat');
        reused = false;
        if reuseExisting && isfile(file)
            S = load(file, 'out');
            if isfield(S, 'out') && validRun(S.out, n, fitFiles, ids, sc)
                out = S.out;
                reused = true;
            end
            clear S
        end
        if reused
            fprintf('\nReusing complete corrected v1.3 result: n=%d\n', n);
        else
            fprintf('\nRunning corrected equilibrium: n=%d\n', n);
            existing = findall(groot, 'Type', 'figure');
            out = RUN_flexible_equilibrium_studies_v1_3(fitFiles, n, sc, "corrected");
            newfig = findall(groot, 'Type', 'figure');
            for k = 1:numel(newfig)
                if ~any(newfig(k) == existing)
                    close(newfig(k));
                end
            end
        end
        assert(validRun(out, n, fitFiles, ids, sc), 'Incomplete or inconsistent result at n=%d.', n);
        U = out.summary;
        U.scenario = string(U.scenario);
        U.caseID = string(U.caseID);
        U.n = repmat(n, height(U), 1);
        U.triangles = repmat(2 * n ^ 2, height(U), 1);
        U.My_geom_Nm = U.My_Nm + U.deltaMy_Nm;
        U.cornerMean_m = mean(U{:, {'corner1_m', 'corner2_m', 'corner3_m', 'corner4_m'}}, 2);
        U.edgeMean_m = mean(U{:, {'edge1_m', 'edge2_m', 'edge3_m', 'edge4_m'}}, 2);
        T = [T; U];  %#ok<AGROW>
        writetable(T, fullfile(dest, 'mesh_convergence_summary.csv'));
        clear out U
    end
    % Compare adjacent meshes using the finer mesh as reference (not exact truth).
    % Thresholds are proposed engineering screening criteria, not error bounds.

    %% Adjacent-mesh convergence checks
    E = table();
    for k = 2:numel(nList)
        for s = 1:numel(sc)
            for j = 1:numel(ids)
                a = T(T.n == nList(k - 1) & T.scenario == sc(s) & T.caseID == ids(j), :);
                b = T(T.n == nList(k) & T.scenario == sc(s) & T.caseID == ids(j), :);
                assert(height(a) == 1 && height(b) == 1, 'Missing or duplicate case.');
                dw = abs(a.maxAbsW_m - b.maxAbsW_m) / max(abs(b.maxAbsW_m), eps);
                dc = abs(a.cornerMean_m - b.cornerMean_m) / max(abs(b.cornerMean_m), eps);
                de = abs(a.edgeMean_m - b.edgeMean_m) / max(abs(b.edgeMean_m), eps);
                dr = abs(a.rmsW_m - b.rmsW_m) / max(abs(b.rmsW_m), eps);
                dEta = norm([a.etaX-b.etaX, a.etaY-b.etaY, a.etaZ-b.etaZ]) / ...
                    max(norm([b.etaX, b.etaY, b.etaZ]), eps);
                dx = abs(a.etaX - b.etaX);
                dz = abs(a.etaZ - b.etaZ);
                dM = abs(a.My_Nm - b.My_Nm);
                dMg = abs(a.My_geom_Nm - b.My_geom_Nm);
                dtheta = abs(a.maxAbsTheta_deg - b.maxAbsTheta_deg);
                passW = max([dw, dc, de, dr]) <= 0.01;
                passF = dEta <= 0.001 && dx <= max(1e-5, 0.001 * abs(b.etaX)) && ...
                    dz <= max(1e-5, 0.001 * abs(b.etaZ));
                passM = dM <= max(1e-5, 0.05 * abs(b.My_Nm)) && ...
                    dMg <= max(1e-5, 0.05 * abs(b.My_geom_Nm));
                row = table(sc(s), ids(j), nList(k - 1), nList(k), 100 * dw, 100 * dc, 100 * de, ...
                    100 * dr, 100 * dEta, dx, dz, dM, dMg, dtheta, passW, passF, passM, passW && ...
                    passF && passM, ...
                    'VariableNames', {'scenario', 'caseID', 'nCoarse', 'nFine', 'maxW_pct', ...
                    'corner_pct', 'edge_pct', 'rmsW_pct', 'etaVector_pct', 'deltaEtaX', 'deltaEtaZ', ...
                    'deltaMy_Nm', 'deltaMyGeom_Nm', 'deltaTheta_deg', 'passDisplacement', ...
                    'passForce', 'passTorque', 'passAll'});
                E = [E; row];  %#ok<AGROW>
            end
        end
    end
    writetable(E, fullfile(dest, 'mesh_convergence_errors.csv'));
    save(fullfile(dest, 'mesh_convergence.mat'), 'T', 'E', 'nList', 'fitFiles');
    % Plot physical quantities vs mesh resolution, not relative errors near zero.

    %% Physical convergence plots
    fields = {'maxAbsW_m', 'etaX', 'etaZ', 'My_Nm', 'My_geom_Nm', 'maxAbsTheta_deg'};
    ylabels = {'max |w| [cm]', '\eta_x', '\eta_z', 'M_y [mN m]', 'M_y^{geom} [mN m]', ...
        'max |\theta| [deg]'};
    scale = [100, 1, 1, 1000, 1000, 1];
    colors = [0.12 0.35 0.75; 0.8 0.15 0.15; 0.77 0.52 0.05; 0.5 0.24 0.65];
    labels = {'Reflective', 'NNA', 'G m30 m1', 'G global'};
    for s = 1:numel(sc)
        f = figure('Color', 'w', 'Position', [100 100 1250 740], 'Visible', 'off');
        tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        for p = 1:numel(fields)
            ax = nexttile(tl);
            hold(ax, 'on');
            grid(ax, 'on');
            box(ax, 'on');
            for j = 1:numel(ids)
                Q = sortrows(T(T.scenario == sc(s) & T.caseID == ids(j), :), 'n');
                plot(ax, Q.n, scale(p) * Q.(fields{p}), '-o', 'Color', colors(j, :), 'LineWidth', ...
                    1.7, 'MarkerSize', 5, 'DisplayName', labels{j});
            end
            xticks(ax, nList);
            xlabel(ax, 'Mesh discretization n');
            ylabel(ax, ylabels{p});
            set(ax, 'FontSize', 13);
            if p == 1
                lg = legend(ax, 'Orientation', 'horizontal');
            end
        end
        lg.Layout.Tile = 'south';
        title(tl, char(sc(s) + " | Corrected equilibrium mesh convergence"), 'Color', 'k');
        name = fullfile(dest, char(sc(s) + "_mesh_convergence"));
        savefig(f, [name '.fig']);
        exportgraphics(f, [name '.png'], 'Resolution', 250);
        close(f);
    end
    fprintf('\nFinest adjacent-mesh comparison (screening only):\n');
    disp(E(E.nFine == max(nList), :));
    fprintf('\nResults: %s\n', dest);
end

function ok = validRun(o, n, files, ids, sc)
% Check that the cache contains the complete corrected study at this mesh and fit set.
    ok = isstruct(o) && ...
        all(isfield(o, {'version', 'transportMode', 'n', 'fitFiles', 'summary', 'freeFallDiagnostic'}));
    if ~ok
        return;
    end
    ok = string(o.version) == "1.3" && string(o.transportMode) == "corrected" && o.n == n && ...
        isequal(string(o.fitFiles(:)), files) && istable(o.summary) && height(o.summary) == 8;
    if ~ok
        return;
    end
    U = o.summary;
    for s = 1:numel(sc)
        for j = 1:numel(ids)
            ok = ok && nnz(string(U.scenario) == sc(s) & string(U.caseID) == ids(j)) == 1;
        end
    end
    ok = ok && all(isfinite(U.elasticCorrectionInf_mixed) & U.elasticCorrectionInf_mixed < 1e-7) && ...
        all(isfinite(U.elasticAccelInf_mixed) & U.elasticAccelInf_mixed < 1e-8) && ...
        o.freeFallDiagnostic.correctedElasticAccelInf < 1e-8 && ...
        o.freeFallDiagnostic.correctedElasticCorrectionInf < 1e-8;
end
