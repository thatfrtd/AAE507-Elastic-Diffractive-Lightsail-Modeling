function out = RUN_gravity_only_equilibrium(n, resultFile, transportMode)
%RUN_GRAVITY_ONLY_EQUILIBRIUM Solve the gravity-only elastic equilibrium at 1 AU.
% Inputs:
%   n             - Even mesh subdivisions per side (default 14).
%   resultFile    - Saved illuminated results for the SAME dynamics mode.
%                   Empty selects the corresponding default result file.
%   transportMode - "legacy" or "corrected" (default).
% Output:
%   out           - Gravity-only state, residuals and comparison data.
% Saves a MAT file, CSV summary, elastic shapes and boom profiles.
% Solar radiation pressure is disabled on the membrane and all vanes.
% Existing illuminated equilibria are loaded, not recomputed.

    %% Inputs and matching illuminated results

    if nargin < 1 || isempty(n)
        n = 14;
    end
    if nargin < 3 || isempty(transportMode)
        transportMode = "corrected";
    end
    transportMode = string(transportMode);
    assert(isscalar(transportMode) && ...
        ismember(transportMode, ["legacy", "corrected"]), ...
        'Choose legacy or corrected dynamics.');
    validateattributes(n, {'numeric'}, ...
        {'scalar', 'integer', '>=', 2, 'finite'});
    assert(mod(n, 2) == 0, 'n must be even.');

    root = fileparts(fileparts(mfilename('fullpath')));
    assert(isfile(fullfile(root, 'reference_prob_data.mat')), ...
        'Place this function in the repository DiffractiveStudies folder.');
    addpath(genpath(root));
    resultsRoot = fullfile(root, 'FlexibleEquilibriumResults');
    meshDir = sprintf('n%d', n);

    if nargin < 2 || isempty(resultFile)
        resultFile = fullfile(resultsRoot, ...
            char("v1_3_" + transportMode), meshDir, ...
            'elastic_equilibrium_results.mat');
        if transportMode == "legacy" && ~isfile(resultFile)
            % Original v1.2 results have no transportMode field.
            resultFile = fullfile(resultsRoot, meshDir, ...
                'elastic_equilibrium_results.mat');
        end
    end
    assert(isfile(resultFile), ...
        'Saved %s illuminated results not found: %s', ...
        char(transportMode), char(resultFile));
    S = load(resultFile, 'out');
    assert(isfield(S, 'out'), 'Expected an out structure in the MAT file.');
    illuminated = S.out;
    assert(isstruct(illuminated) && isscalar(illuminated) && ...
        all(isfield(illuminated, {'n', 'mesh', 'mask', 'results'})), ...
        'Unexpected illuminated result schema.');
    if isfield(illuminated, 'transportMode')
        savedMode = string(illuminated.transportMode);
    elseif isfield(illuminated, 'version') && ...
            strcmp(string(illuminated.version), "1.2")
        savedMode = "legacy";
    else
        error('Cannot identify the dynamics formulation in %s.', char(resultFile));
    end
    assert(isscalar(savedMode) && savedMode == transportMode, ...
        'Dynamics mismatch: requested %s, saved %s.', ...
        char(transportMode), char(savedMode));
    assert(illuminated.n == n, 'Saved mesh subdivision mismatch.');
    R = illuminated.results;
    assert(isstruct(R) && ~isempty(R) && ...
        all(isfield(R, {'scenario', 'caseID', 'q_full'})), ...
        'Missing illuminated equilibrium shapes.');
    sc = string({R.scenario});
    ids = string({R.caseID});
    iReflective = find(sc == "1AU" & ids == "Reflective");
    iDiffractive = find(sc == "1AU" & ids == "NNA_HQ_Hermite");
    assert(isscalar(iReflective) && isscalar(iDiffractive), ...
        'Expected one reflective and one NNA result at 1 AU.');
    qReflective = R(iReflective).q_full(:);
    qDiffractive = R(iDiffractive).q_full(:);

    %% Structural model (same as the illuminated v1.3 solver)

    S = load(fullfile(root, 'reference_prob_data.mat'), 'ref');
    ref = S.ref;
    muS = 132712440017.99;  % Solar GM [km^3/s^2]
    R0 = ref.r_0;          % Reference heliocentric radius [m]
    OmegaK = sqrt(muS / (R0 * 1e-3)^3);
    g0 = OmegaK^2 * R0;
    ref.S_0 = 0;

    mesh = construct_mesh(n, ref.L);
    nw = (n + 1)^2;
    [K, ~] = assemble_stiffness_matrix(n, mesh, ref);
    [M, ~] = assemble_mass_matrix(n, mesh, ref, 'consistent');
    mask = true(size(M, 1), 1);
    mask(6 + [n^2/2+n+1, nw+n/2+1, nw+n+n/2+2]) = false;
    K = K(mask, mask);
    M = M(mask, mask);
    D = assemble_damping_matrix(K, M, ref.zeta);
    N = size(M, 1);
    ne = N - 6;
    elasticMask = mask(7:end);
    assert(isequal(mesh.p, illuminated.mesh.p) && ...
        isequal(mesh.t, illuminated.mesh.t) && ...
        isequal(mask(:), illuminated.mask(:)), ...
        'Saved mesh or boundary conditions differ from the current model.');
    assert(numel(qReflective) == numel(elasticMask) && ...
        numel(qDiffractive) == numel(elasticMask) && ...
        all(isfinite([qReflective; qDiffractive])), ...
        'Invalid saved illuminated elastic coordinates.');

    KD = decomposition(K(7:end, 7:end));
    Se = M(7:end, 7:end) - M(7:end, 1:6) * ...
        (M(1:6, 1:6) \ M(1:6, 7:end));

    %% Equations of motion

    zero = zeros(4, 1);
    sun = zeros(3, 1);
    rawEOM = @(x) reference_EoM_optical(0, x, zero, zero, ...
        K, M, D, n, mesh, ref, muS, sun, mask, []);
    transportMap = M \ [zeros(6, 3); M(7:end, 1:3)];
    correctedEOM = @(x) local_transport(x, rawEOM(x), transportMap);
    if transportMode == "legacy"
        EOM = rawEOM;
        dynamicsTitle = 'Original dynamics';
    else
        EOM = correctedEOM;
        dynamicsTitle = 'Corrected dynamics';
    end

    % Unknowns are Omega/OmegaK and the unconstrained elastic coordinates.
    % Euler angles are evaluated at zero; their orbital rates are not zero.
    makeState = @(z) [0; 0; R0; zeros(3, 1); z(2:end); ...
        R0*OmegaK*z(1); 0; 0; 0; OmegaK*z(1); 0; zeros(ne, 1)];

    %% Flat-state consistency checks (both formulations)

    zFlat = [1; zeros(ne, 1)];
    xFlat = makeState(zFlat);
    xdLegacy = rawEOM(xFlat);
    xdCorrected = correctedEOM(xFlat);
    rLegacy = KD \ (Se * xdLegacy(N+7:end));
    rCorrected = KD \ (Se * xdCorrected(N+7:end));
    aTransport = cross(xFlat(N+4:N+6), xFlat(N+1:N+3));
    expectedDelta = [zeros(6, 1); M(7:end, 1:3)*aTransport];
    actualDelta = M * (xdLegacy(N+1:end) - xdCorrected(N+1:end));
    loadClosure = norm(actualDelta - expectedDelta, inf);
    missingTermMatch = norm(rLegacy - KD \ expectedDelta(7:end), inf);
    assert(loadClosure < 1e-10*(1 + norm(expectedDelta, inf)), ...
        'Transport generalized-load identity failed.');
    assert(norm(xdCorrected(N+7:end), inf) < 1e-8 && ...
        norm(rCorrected, inf) < 1e-8, ...
        'Corrected flat-state free-fall diagnostic failed.');

    fprintf('\n=== Gravity only | 1 AU | n=%d | %s ===\n', ...
        n, char(transportMode));
    fprintf('Illuminated reference: %s\n', char(resultFile));
    fprintf('Legacy flat elastic acceleration:    %.12e\n', norm(xdLegacy(N+7:end), inf));
    fprintf('Corrected flat elastic acceleration: %.12e\n', norm(xdCorrected(N+7:end), inf));
    fprintf('Legacy flat stiffness correction:    %.12e\n', norm(rLegacy, inf));
    fprintf('Corrected flat stiffness correction: %.12e\n', norm(rCorrected, inf));
    fprintf('Missing-term match / load closure: %.3e / %.3e\n', missingTermMatch, loadClosure);

    %% Solve relative equilibrium

    residual = @(z) local_residual(EOM(makeState(z)), N, KD, Se, g0);
    opts = optimoptions('fsolve', 'Display', 'off', ...
        'FunctionTolerance', 1e-11, 'StepTolerance', 1e-11, ...
        'MaxIterations', 100, ...
        'MaxFunctionEvaluations', max(5000, 30*(ne+1)), ...
        'FiniteDifferenceType', 'central');

    % Same flat initial state as the illuminated reference solver.
    [z, r, flag] = fsolve(residual, zFlat, opts);
    x = makeState(z);
    xd = EOM(x);
    elasticAccel = xd(N+7:end);
    elasticCorrection = KD \ (Se * elasticAccel);
    rigidAccel = xd(N+1:N+3);
    angularAccel = xd(N+4:N+6);
    assert(all(isfinite([z; xd; r])) && z(1) > 0, 'Invalid equilibrium state.');
    assert(norm(r, inf) < 1e-8, 'Scaled equilibrium residual too large.');
    assert(norm(elasticAccel, inf) < 1e-9, 'Elastic acceleration equilibrium failed.');
    assert(norm(elasticCorrection, inf) < 1e-8, 'Elastic stiffness correction too large.');
    assert(norm(rigidAccel, inf) < 1e-8, 'Rigid translation equilibrium failed.');
    assert(norm(angularAccel, inf) < 1e-10, 'Rigid rotation equilibrium failed.');
    assert(norm(xd(1:3), inf) < 1e-7, 'Relative position equilibrium failed.');
    assert(norm(xd(7:N), inf) < 1e-12, 'Elastic velocity equilibrium failed.');
    % Check the unmodified repository EoM against the optical adapter.
    native = reference_EoM(0, x, zero, zero, K, M, D, n, mesh, ref, muS, sun, mask);
    assert(norm(native - rawEOM(x), inf) < 1e-10, 'Native/adapter EoM mismatch.');
    if flag <= 0
        warning('fsolve flag %d; independent residual checks passed.', flag);
    end

    %% Recover full shape and assemble same-mode comparison

    qFull = zeros(numel(elasticMask), 1);
    qFull(elasticMask) = z(2:end);
    w = qFull(1:nw);
    W = [w, qReflective(1:nw), qDiffractive(1:nw)];
    labels = ["Gravity only", "Reflective", "Diffractive"];
    maxAbsW = max(abs(w));
    if transportMode == "corrected" && maxAbsW > 1e-8
        warning('Corrected gravity-only displacement exceeds 10 nm; investigate residual loading.');
    end
    summary = table(labels(:), repmat(transportMode, 3, 1), ...
        min(W, [], 1).', max(W, [], 1).', max(abs(W), [], 1).', ...
        sqrt(mean(W.^2, 1)).', 'VariableNames', ...
        {'Case', 'TransportMode', 'MinW_m', 'MaxW_m', 'MaxAbsW_m', 'RmsW_m'});
    fprintf('Omega / OmegaK: %.15g | fsolve flag: %d\n', z(1), flag);
    fprintf('Scaled residual / elastic acceleration: %.3e / %.3e\n', ...
        norm(r, inf), norm(elasticAccel, inf));
    disp(summary);

    %% Save results before plotting

    outputDir = fullfile(resultsRoot, char("gravity_only_" + transportMode), meshDir);
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    out = struct;
    out.n = n;
    out.mesh = mesh;
    out.mask = mask;
    out.transportMode = transportMode;
    out.illuminatedResultFile = char(resultFile);
    out.x = x;
    out.xdot = xd;
    out.q_full = qFull;
    out.radius_m = R0;
    out.omega = z(1)*OmegaK;
    out.omegaKeplerian = OmegaK;
    out.minW = min(w);
    out.maxW = max(w);
    out.maxAbsW = maxAbsW;
    out.rmsW = sqrt(mean(w.^2));
    out.exitflag = flag;
    out.residual = r;
    out.rigidAccel = rigidAccel;
    out.angularAccel = angularAccel;
    out.elasticAccelInf = norm(elasticAccel, inf);
    out.elasticCorrectionInf = norm(elasticCorrection, inf);
    out.flatLegacyElasticAccelInf = norm(xdLegacy(N+7:end), inf);
    out.flatCorrectedElasticAccelInf = norm(xdCorrected(N+7:end), inf);
    out.flatLegacyElasticCorrectionInf = norm(rLegacy, inf);
    out.flatCorrectedElasticCorrectionInf = norm(rCorrected, inf);
    out.loadClosureInf = loadClosure;
    out.missingTermMatchInf = missingTermMatch;
    out.comparisonW = W;
    out.comparisonLabels = labels;
    out.summary = summary;
    save(fullfile(outputDir, 'gravity_only_equilibrium_results.mat'), 'out');
    writetable(summary, fullfile(outputDir, 'gravity_only_comparison.csv'));
    local_plot_shapes(mesh, W, labels, outputDir, dynamicsTitle);
    local_plot_booms(mesh, n, W, labels, outputDir, dynamicsTitle);
    fprintf('Saved results: %s\n', outputDir);
end

function xd = local_transport(x, xd, transportMap)
% Apply only the missing generalized elastic transport load.
    N = size(transportMap, 1);
    xd(N+1:end) = xd(N+1:end) - transportMap * ...
        cross(x(N+4:N+6), x(N+1:N+3));
end

function r = local_residual(xd, N, KD, Se, g0)
% Radial acceleration and stiffness-preconditioned elastic residual.
    r = [xd(N+3)/g0; KD \ (Se*xd(N+7:end))];
end

function local_plot_shapes(mesh, W, labels, outputDir, dynamicsTitle)
% Compare three signed displacement fields on common physical scales.
    lo = min([0; W(:)]);
    hi = max([0; W(:)]);
    if hi <= lo
        hi = lo + 1e-9;
    end
    f = figure('Color', 'w', 'Position', [50 80 1900 850], ...
        'Name', 'Gravity-only equilibrium comparison');
    tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:size(W, 2)
        ax = nexttile(tl);
        patch(ax, 'Faces', mesh.t', 'Vertices', [mesh.p', W(:, j)], ...
            'FaceVertexCData', W(:, j), 'FaceColor', 'interp', ...
            'EdgeColor', [.35 .35 .35], 'LineWidth', .25);
        view(ax, 35, 25);
        axis(ax, 'tight');
        daspect(ax, [1 1 .01]);
        xlim(ax, [min(mesh.p(1, :)), max(mesh.p(1, :))]);
        ylim(ax, [min(mesh.p(2, :)), max(mesh.p(2, :))]);
        zlim(ax, [lo hi]);
        clim(ax, [lo hi]);
        local_style(ax);
        ax.ZColor = 'k';
        zticks(ax, linspace(lo, hi, 3));
        ztickformat(ax, '%.2f');
        xlabel(ax, '$x$ [m]', 'Interpreter', 'latex', 'FontSize', 24, 'Color', 'k');
        ylabel(ax, '$y$ [m]', 'Interpreter', 'latex', 'FontSize', 24, 'Color', 'k');
        zlabel(ax, '$w$ [m]', 'Interpreter', 'latex', 'FontSize', 24, 'Color', 'k');
        a = max(abs(W(:, j)));
        if a < 1e-8
            subtitleText = '$\max |w| < 10^{-8}\,\mathrm{m}$';
        else
            subtitleText = sprintf('$\\max |w| = %.4f\\,\\mathrm{m}$', a);
        end
        title(ax, {char(labels(j)), subtitleText}, ...
            'Interpreter', 'latex', 'FontSize', 24, 'Color', 'k');
    end
    colormap(f, parula(256));
    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.FontSize = 22;
    cb.TickLabelInterpreter = 'latex';
    cb.Color = 'k';
    cb.Label.String = '$w$ [m]';
    cb.Label.Interpreter = 'latex';
    cb.Label.FontSize = 24;
    cb.Label.Color = 'k';
    title(tl, {['1 AU | ' dynamicsTitle], ...
        'Elastic shapes, vertical scale $100\times$'}, ...
        'Interpreter', 'latex', 'FontSize', 28, 'Color', 'k');
    local_save(f, outputDir, '1AU_elastic_shapes_gravity_comparison');
end

function local_plot_booms(mesh, n, W, labels, outputDir, dynamicsTitle)
% Compare both diagonal boom displacement profiles.
    nw = (n+1)^2;
    colors = [.15 .15 .15; .78 .27 .04; 0 .34 .70];
    styles = {'--', '-', '-'};
    lo = min([0; W(:)]);
    hi = max([0; W(:)]);
    margin = .08*max(hi-lo, 1e-9);
    f = figure('Color', 'w', 'Position', [80 80 1550 700], ...
        'Name', 'Gravity-only boom comparison');
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for b = 1:2
        ax = nexttile(tl);
        hold(ax, 'on');
        local_style(ax);
        if b == 1
            ids = 1:n+2:nw;
        else
            ids = n+1:n:nw-n;
        end
        s = linspace(-norm(mesh.p(:, ids(1))), ...
            norm(mesh.p(:, ids(end))), numel(ids));
        for j = 1:size(W, 2)
            plot(ax, s, W(ids, j), 'Color', colors(j, :), ...
                'LineStyle', styles{j}, 'LineWidth', 2.5, ...
                'Marker', 'o', 'MarkerSize', 5, 'DisplayName', char(labels(j)));
        end
        ylim(ax, [lo-margin, hi+margin]);
        xlabel(ax, 'Boom coordinate [m]', 'Interpreter', 'latex', 'FontSize', 24, 'Color', 'k');
        ylabel(ax, '$w$ [m]', 'Interpreter', 'latex', 'FontSize', 24, 'Color', 'k');
        title(ax, sprintf('Boom %d', b), 'Interpreter', 'latex', 'FontSize', 26, 'Color', 'k');
    end
    lg = legend(ax, 'Interpreter', 'latex', 'FontSize', 22, ...
        'NumColumns', 3, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
    lg.Layout.Tile = 'south';
    title(tl, {['1 AU | ' dynamicsTitle], 'Elastic displacement along booms'}, ...
        'Interpreter', 'latex', 'FontSize', 28, 'Color', 'k');
    local_save(f, outputDir, '1AU_boom_profiles_gravity_comparison');
end

function local_style(ax)
    grid(ax, 'on');
    box(ax, 'on');
    set(ax, 'FontSize', 22, 'TickLabelInterpreter', 'latex', ...
        'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
        'LineWidth', 1.2, 'GridColor', [.35 .35 .35], 'GridAlpha', .3);
end

function local_save(f, outputDir, name)
    drawnow;
    savefig(f, fullfile(outputDir, [name '.fig']));
    exportgraphics(f, fullfile(outputDir, [name '.png']), ...
        'Resolution', 300, 'BackgroundColor', 'white');
end
