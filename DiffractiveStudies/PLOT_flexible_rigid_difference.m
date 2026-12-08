function PLOT_flexible_rigid_difference(resultFile)
% PLOT_FLEXIBLE_RIGID_DIFFERENCE
% Visualize the spatial separation between matched rigid and flexible
% diffractive sail equilibria.
%
% Input:
%     resultFile - Path to the saved equilibrium_results.mat file.
%                  Defaults to the dense spatial n = 14 study.
%
% Output:
%     Spatial equilibrium separation figure saved as FIG and PNG.
%
% Flexible equilibrium positions are colored by their distance from
% the corresponding rigid equilibria. Only mutual-nearest matches
% at identical sampled attitudes are considered.

    %% Load saved results

    if nargin < 1 || isempty(resultFile)
        resultFile = fullfile(pwd, ...
            'FlexibleSubl1Results', ...
            'rigid-v1.4', ...
            'spatial_dense_v1_1_3', ...
            'n14', ...
            'equilibrium_results.mat');
    end

    assert(isfile(resultFile), ...
        'Results file not found: %s', resultFile);

    S = load(resultFile, 'out');
    O = S.out;

    T = O.roots;
    U = O.matches;

    assert(istable(T) && ~isempty(T), ...
        'Missing equilibrium results.');

    assert(istable(U) && ~isempty(U), ...
        'Missing rigid-flexible matches.');

    %% Select matched diffractive equilibria

    caseID = "NNA_HQ_Hermite";

    idx = string(U.caseID) == caseID & U.mutualNearest;

    U = U(idx, :);

    assert(~isempty(U), ...
        'No matched diffractive equilibria found.');

    rigid = T(U.rigidRow, :);
    flexible = T(U.flexRow, :);

    assert(all(string(rigid.model) == "Rigid") && ...
           all(string(flexible.model) == "Flexible"), ...
           'Invalid rigid-flexible matching indices.');

    assert(all(string(rigid.caseID) == caseID) && ...
           all(string(flexible.caseID) == caseID), ...
           'Inconsistent optical cases.');

    assert(all(rigid.theta_deg == flexible.theta_deg) && ...
           all(rigid.phi_deg == flexible.phi_deg) && ...
           all(rigid.clock_deg == flexible.clock_deg), ...
           'Matched configurations have different sampled attitudes.');

    %% Calculate equilibrium position differences

    rRigid = [rigid.x, rigid.y, rigid.z];
    rFlexible = [flexible.x, flexible.y, flexible.z];

    deltaR = (rFlexible - rRigid) * O.R0 / 1000;

    shiftKm = vecnorm(deltaR, 2, 2);

    assert(all(isfinite(shiftKm)), ...
        'Nonfinite equilibrium separation.');

    % Verify consistency with the original matching results.

    savedShiftKm = U.positionShift_R0 * O.R0 / 1000;

    assert(max(abs(shiftKm - savedShiftKm)) < 1e-5, ...
        'Inconsistent saved equilibrium separation.');

    %% Visualization parameters

    axisFontSize = 24;
    labelFontSize = 28;
    titleFontSize = 30;
    legendFontSize = 22;
    colorbarFontSize = 24;

    markerSize = 45;
    earthColor = [0.05 0.55 0.48];

    shiftColormap = turbo(256);

    % Display separations below 1 m using the lowest color.
    % The physical separation data remain unchanged.

    minShiftKm = 1e-3;

    colorValues = log10(max(shiftKm, minShiftKm));

    minExponent = log10(minShiftKm);
    maxExponent = max(minExponent + 1, ceil(max(colorValues)));

    colorLimits = [minExponent, maxExponent];

    %% Classical L1 reference

    aS = 132712440017.99 * 1e9 / ...
        (O.Omega^2 * O.R0^3);

    aE = 398600.4415 * 1e9 / ...
        (O.Omega^2 * O.R0^3);

    L1 = fzero(@(x) ...
        x - aS / x^2 + aE / (1 - x)^2 ...
        - O.indirect * aE, [0.9 0.99999]);

    %% Coordinate limits

    % Retain the coordinate limits of the diffractive close-up.

    idx = string(T.caseID) == caseID;

    xValues = [T.x(idx); 1; L1];

    xSpan = max(max(xValues) - min(xValues), 0.005);

    xLimits = [min(xValues) - 0.08 * xSpan, ...
               max(xValues) + 0.08 * xSpan];

    yLimits = 1.15 * max([abs(T.y(idx)); 0.001]) * [-1 1];

    zLimits = 1.15 * max([abs(T.z(idx)); 0.001]) * [-1 1];

    %% Initialize figure

    f = figure( ...
        'Color', 'w', ...
        'Position', [80 60 1600 1100], ...
        'Name', 'Rigid-flexible equilibrium separation');

    tl = tiledlayout(f, 1, 1, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    ax = nexttile(tl);

    hold(ax, 'on');
    grid(ax, 'on');
    box(ax, 'on');

    set(ax, ...
        'FontSize', axisFontSize, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', 1.5, ...
        'Color', 'w', ...
        'XColor', 'k', ...
        'YColor', 'k', ...
        'ZColor', 'k', ...
        'GridColor', [0.35 0.35 0.35], ...
        'GridAlpha', 0.30, ...
        'Projection', 'orthographic');

    %% Plot matched flexible equilibrium positions

    % Order points by increasing separation.

    [~, order] = sort(shiftKm, 'ascend');

    scatter3(ax, ...
        rFlexible(order, 1), ...
        rFlexible(order, 2), ...
        rFlexible(order, 3), ...
        markerSize, ...
        colorValues(order), ...
        'filled', ...
        'HandleVisibility', 'off');

    %% Earth and classical L1

    hEarth = scatter3(ax, 1, 0, 0, ...
        140, earthColor, 'filled', ...
        'MarkerEdgeColor', 'k', ...
        'LineWidth', 1.2, ...
        'DisplayName', 'Earth center');

    % Draw L1 after the equilibrium cloud.

    hL1 = plot3(ax, L1, 0, 0, 'd', ...
        'LineStyle', 'none', ...
        'MarkerSize', 16, ...
        'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'w', ...
        'LineWidth', 2, ...
        'DisplayName', 'Classical $L_1$');

    ax.SortMethod = 'childorder';

    %% Coordinate axes

    xlim(ax, xLimits);
    ylim(ax, yLimits);
    zlim(ax, zLimits);

    ax.DataAspectRatioMode = 'auto';
    ax.PlotBoxAspectRatioMode = 'auto';

    view(ax, 40, 23);

    xlabel(ax, '$x/R_0$', ...
        'Interpreter', 'latex', ...
        'FontSize', labelFontSize, ...
        'Color', 'k');

    ylabel(ax, '$y/R_0$', ...
        'Interpreter', 'latex', ...
        'FontSize', labelFontSize, ...
        'Color', 'k');

    zlabel(ax, '$z/R_0$', ...
        'Interpreter', 'latex', ...
        'FontSize', labelFontSize, ...
        'Color', 'k');

    %% Logarithmic colorbar

    colormap(ax, shiftColormap);
    clim(ax, colorLimits);

    cb = colorbar(ax);

    cb.Layout.Tile = 'east';

    exponents = minExponent:maxExponent;

 tickLabels = compose('$10^{%d}$', exponents);
tickLabels{1} = '$\leq 10^{-3}$';

    cb.Ticks = exponents;
    cb.TickLabels = tickLabels;

    cb.TickLabelInterpreter = 'latex';
    cb.FontSize = colorbarFontSize;
    cb.Color = 'k';

    cb.Label.String = ...
        '$\|\Delta\mathbf{r}\|$ [km]';

    cb.Label.Interpreter = 'latex';
    cb.Label.FontSize = labelFontSize;
    cb.Label.Color = 'k';

    %% Title and legend

    title(tl, ...
        {'Diffractive rigid--flexible equilibrium separation', ...
         'Independent coordinate scales'}, ...
        'Interpreter', 'latex', ...
        'FontSize', titleFontSize, ...
        'Color', 'k');

    lg = legend(ax, [hL1, hEarth], ...
        'Interpreter', 'latex', ...
        'FontSize', legendFontSize, ...
        'NumColumns', 2, ...
        'TextColor', 'k', ...
        'Color', 'w', ...
        'EdgeColor', 'k');

    lg.Layout.Tile = 'south';

    %% Export figure

    outputDir = fullfile(fileparts(char(resultFile)), ...
        'PresentationCloseups');

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    outputName = fullfile(outputDir, ...
        'diffractive_rigid_flexible_difference');

    drawnow;

    savefig(f, [outputName '.fig']);

    exportgraphics(f, [outputName '.png'], ...
        'Resolution', 300, ...
        'BackgroundColor', 'white');

    %% Report separation statistics

    fprintf('\nMatched equilibria: %d\n', numel(shiftKm));
    fprintf('Minimum separation: %.6g km\n', min(shiftKm));
    fprintf('Median separation:  %.6g km\n', median(shiftKm));
    fprintf('Maximum separation: %.6g km\n', max(shiftKm));

    fprintf('\nFigure saved to:\n%s\n', outputDir);

end