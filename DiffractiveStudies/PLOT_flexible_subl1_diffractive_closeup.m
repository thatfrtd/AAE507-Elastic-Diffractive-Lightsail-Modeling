function PLOT_flexible_subl1_diffractive_closeup(resultFile)
% PLOT_FLEXIBLE_SUBL1_DIFFRACTIVE_CLOSEUP
% Compare reflective and diffractive spatial equilibria, coloring the
% diffractive configurations according to their nominal incidence angle.
%
% Input:
%     resultFile - Path to the saved equilibrium_results.mat file.
%                  Defaults to the dense spatial n = 14 study.
%
% Output:
%     Three-dimensional equilibrium comparison saved as FIG and PNG.
%
% Coordinates are normalized by the Sun-Earth distance R0.
% Independent coordinate scales are used for visualization.
% Hollow and filled markers represent rigid and flexible configurations,
% respectively.

    %% Load saved equilibrium results
    if nargin < 1 || isempty(resultFile)
        resultFile = fullfile(pwd, ...
            'FlexibleSubl1Results', 'rigid-v1.4', ...
            'spatial_dense_v1_1_3', 'n14', 'equilibrium_results.mat');
    end

    assert(isfile(resultFile), ...
        'Equilibrium results file not found: %s', resultFile);

    S = load(resultFile, 'out');
    O = S.out;
    T = O.roots;

    assert(istable(T) && ~isempty(T), ...
        'No spatial equilibrium results found.');

    requiredFields = {'x', 'y', 'z', 'caseID', 'model', 'theta_deg'};
    assert(all(ismember(requiredFields, T.Properties.VariableNames)), ...
        'Unexpected equilibrium results format.');

    T.caseID = string(T.caseID);
    T.model = string(T.model);

    caseIDs = ["Reflective", "NNA_HQ_Hermite"];
    caseNames = ["Reflective", "Diffractive"];
    modelNames = ["Rigid", "Flexible"];

    assert(all(ismember(caseIDs, unique(T.caseID))), ...
        'Reflective or diffractive results are missing.');

    %% Visualization parameters
    axisFontSize = 24;
    labelFontSize = 28;
    titleFontSize = 30;
    legendFontSize = 22;
    colorbarFontSize = 24;

    rigidMarkerSize = 65;
    flexibleMarkerSize = 32;
    markerLineWidth = 1.5;

    reflectiveColor = [0.30 0.32 0.35];
    earthColor = [0.05 0.55 0.48];
    colors = [
    0.1294 0.4000 0.6745;
    0.4039 0.6627 0.8118;
    0.9686 0.9686 0.9686;
    0.9373 0.5412 0.3843;
    0.6980 0.0941 0.1686
];
incidenceColormap = interp1(linspace(0,1,5), colors, linspace(0,1,256));
    incidenceLimits = [-90 90];

    %% Classical L1 reference
    % Use the same orbital convention as the saved equilibrium study.
    aS = 132712440017.99 * 1e9 / (O.Omega^2 * O.R0^3);
    aE = 398600.4415 * 1e9 / (O.Omega^2 * O.R0^3);
    L1 = fzero(@(x) x - aS / x^2 + aE / (1 - x)^2 ...
        - O.indirect * aE, [0.9 0.99999]);

    %% Coordinate limits
    % Reflective configurations outside the close-up remain clipped.
    idx = T.caseID == caseIDs(2);
    xValues = [T.x(idx); 1; L1];
    xSpan = max(max(xValues) - min(xValues), 0.005);
    xLimits = [min(xValues) - 0.08 * xSpan, ...
               max(xValues) + 0.08 * xSpan];
    yLimits = 1.15 * max([abs(T.y(idx)); 0.001]) * [-1 1];
    zLimits = 1.15 * max([abs(T.z(idx)); 0.001]) * [-1 1];

    %% Initialize figure
    f = figure('Color', 'w', 'Position', [80 60 1600 1100], ...
        'Name', 'Reflective and diffractive equilibria');
    tl = tiledlayout(f, 1, 1, ...
        'TileSpacing', 'compact', 'Padding', 'compact');
    ax = nexttile(tl);
    hold(ax, 'on');
    grid(ax, 'on');
    box(ax, 'on');

    set(ax, 'FontSize', axisFontSize, ...
        'TickLabelInterpreter', 'latex', 'LineWidth', 1.5, ...
        'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
        'GridColor', [0.35 0.35 0.35], 'GridAlpha', 0.30, ...
        'Projection', 'orthographic');

    %% Plot equilibrium configurations
    hCases = gobjects(1, 4);
    for g = 1:numel(caseIDs)
        for k = 1:numel(modelNames)
            idx = T.caseID == caseIDs(g) & T.model == modelNames(k);
            Q = T(idx, :);
            assert(~isempty(Q), 'Missing %s %s equilibria.', ...
                caseNames(g), modelNames(k));

            xyz = [Q.x, Q.y, Q.z];
            xyz(abs(xyz) < 1e-12) = 0;

            % Remove repeated plotting positions; retain distinct incidence
            % angles for diffractive configurations.
            if g == 1
                [~, ii] = unique(round(xyz / 1e-9), 'rows', 'stable');
                pointColors = reflectiveColor;
            else
                [~, ii] = unique([round(xyz / 1e-9), Q.theta_deg], ...
                    'rows', 'stable');
                pointColors = Q.theta_deg(ii);
            end
            xyz = xyz(ii, :);
            displayName = caseNames(g) + " " + lower(modelNames(k));
            hIndex = 2 * (g - 1) + k;

            if k == 1
                hCases(hIndex) = scatter3(ax, xyz(:, 1), xyz(:, 2), ...
                    xyz(:, 3), rigidMarkerSize, pointColors, 'o', ...
                    'MarkerFaceColor', 'none', 'MarkerEdgeColor', 'flat', ...
                    'LineWidth', markerLineWidth, 'DisplayName', displayName);
            else
                hCases(hIndex) = scatter3(ax, xyz(:, 1), xyz(:, 2), ...
                    xyz(:, 3), flexibleMarkerSize, pointColors, 'filled', ...
                    'DisplayName', displayName);
            end
        end
    end

    %% Earth and classical L1
    hEarth = scatter3(ax, 1, 0, 0, 140, earthColor, 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.2, ...
        'DisplayName', 'Earth center');

    % Draw L1 last, above the equilibrium clouds. A white outline separates
    % the black diamond from the colored points underneath it.
    hL1 = plot3(ax, L1, 0, 0, 'd', 'LineStyle', 'none', ...
        'MarkerSize', 16, 'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'w', 'LineWidth', 2, ...
        'DisplayName', 'Classical $L_1$');

    %% Coordinate axes
    xlim(ax, xLimits);
    ylim(ax, yLimits);
    zlim(ax, zLimits);
    ax.DataAspectRatioMode = 'auto';
    ax.PlotBoxAspectRatioMode = 'auto';
    view(ax, 40, 23);

    % In 3-D, depth sorting can hide reference markers even if drawn last.
    % Use child order so L1 remains visible at its true coordinates.
    ax.SortMethod = 'childorder';

    xlabel(ax, '$x/R_0$', 'Interpreter', 'latex', ...
        'FontSize', labelFontSize, 'Color', 'k');
    ylabel(ax, '$y/R_0$', 'Interpreter', 'latex', ...
        'FontSize', labelFontSize, 'Color', 'k');
    zlabel(ax, '$z/R_0$', 'Interpreter', 'latex', ...
        'FontSize', labelFontSize, 'Color', 'k');

    %% Incidence angle colorbar
    colormap(ax, incidenceColormap);
    clim(ax, incidenceLimits);
    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.Ticks = -90:30:90;
    cb.TickLabelInterpreter = 'latex';
    cb.FontSize = colorbarFontSize;
    cb.Color = 'k';
    cb.Label.String = '$\theta$ [deg]';
    cb.Label.Interpreter = 'latex';
    cb.Label.FontSize = labelFontSize;
    cb.Label.Color = 'k';

    %% Title and legend
    title(tl, {'Reflective and diffractive equilibria', ...
        'Independent coordinate scales'}, 'Interpreter', 'latex', ...
        'FontSize', titleFontSize, 'Color', 'k');

    % Explicit handles retain the original legend order independently of
    % the rendering order of the reference markers.
    lg = legend(ax, [hCases, hL1, hEarth], ...
        'Interpreter', 'latex', 'FontSize', legendFontSize, ...
        'NumColumns', 3, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');
    lg.Layout.Tile = 'south';
    lg.Box = 'on';

    %% Export figure
    outputDir = fullfile(fileparts(char(resultFile)), 'PresentationCloseups');
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    outputName = fullfile(outputDir, 'closeup_reflective_diffractive');
    drawnow;
    savefig(f, [outputName '.fig']);
    exportgraphics(f, [outputName '.png'], ...
        'Resolution', 300, 'BackgroundColor', 'white');
    fprintf('Figure saved to:\n%s\n', outputDir);
end
