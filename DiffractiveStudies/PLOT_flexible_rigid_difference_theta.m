function PLOT_flexible_rigid_difference_theta(resultFile)
% PLOT_FLEXIBLE_RIGID_DIFFERENCE_THETA
% Visualize rigid-flexible diffractive equilibrium separation as a
% function of nominal incidence angle and transverse orbital position.
%
% Input:
%   resultFile - Path to the saved equilibrium_results.mat file.
%
% Output:
%   Incidence-angle separation map saved as FIG and PNG.
%
% Only mutual-nearest equilibrium pairs at identical sampled attitudes
% are considered. No equilibrium calculations are repeated.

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
           'Matched configurations have different attitudes.');

    %% Calculate equilibrium separation

    rRigid = [rigid.x, rigid.y, rigid.z];

    rFlexible = [flexible.x, flexible.y, flexible.z];

    deltaR = (rFlexible - rRigid) * O.R0 / 1000;

    shiftKm = vecnorm(deltaR, 2, 2);

    assert(all(isfinite(shiftKm)), ...
        'Nonfinite equilibrium separation.');

    savedShiftKm = U.positionShift_R0 * O.R0 / 1000;

    assert(max(abs(shiftKm - savedShiftKm)) < 1e-5, ...
        'Inconsistent saved equilibrium separation.');

    theta = flexible.theta_deg;

    y = flexible.y;

    %% Visualization parameters

    axisFontSize = 24;
    labelFontSize = 28;
    titleFontSize = 30;
    colorbarFontSize = 24;

    markerSize = 45;

    shiftColormap = turbo(256);

    % Same logarithmic color scale as the spatial separation plot.

    minShiftKm = 1e-3;

    colorValues = log10(max(shiftKm, minShiftKm));

    colorLimits = [-3 5];

    %% Coordinate limits

    idx = string(T.caseID) == caseID;

    yLimits = 1.15 * max([abs(T.y(idx)); 0.001]) ...
        * [-1 1];

    %% Initialize figure

    f = figure( ...
        'Color', 'w', ...
        'Position', [80 60 1400 1100], ...
        'Name', 'Incidence-angle equilibrium separation');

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
        'GridColor', [0.35 0.35 0.35], ...
        'GridAlpha', 0.30, ...
        'SortMethod', 'childorder', ...
        'Layer', 'bottom');

    %% Plot equilibrium separation

    % Plot smaller separations first so larger differences
    % remain visible wherever projected points overlap.

    [~, order] = sort(shiftKm, 'ascend');

    scatter(ax, ...
        theta(order), ...
        y(order), ...
        markerSize, ...
        colorValues(order), ...
        'filled');

    %% Coordinate axes

    xlim(ax, [-90 90]);
    ylim(ax, yLimits);

    xticks(ax, -90:30:90);

    xlabel(ax, '$\theta$ [deg]', ...
        'Interpreter', 'latex', ...
        'FontSize', labelFontSize, ...
        'Color', 'k');

    ylabel(ax, '$y/R_0$', ...
        'Interpreter', 'latex', ...
        'FontSize', labelFontSize, ...
        'Color', 'k');

    %% Logarithmic colorbar

    colormap(ax, shiftColormap);
    clim(ax, colorLimits);

    cb = colorbar(ax);
    cb.Layout.Tile = 'east';

    exponents = colorLimits(1):colorLimits(2);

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

    %% Title

    title(tl, ...
        {'Diffractive rigid--flexible equilibrium separation', ...
         'Dependence on incidence angle'}, ...
        'Interpreter', 'latex', ...
        'FontSize', titleFontSize, ...
        'Color', 'k');

    %% Export figure

    outputDir = fullfile(fileparts(char(resultFile)), ...
        'PresentationCloseups');

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    outputName = fullfile(outputDir, ...
        'diffractive_rigid_flexible_difference_theta');

    drawnow;

    savefig(f, [outputName '.fig']);

    exportgraphics(f, [outputName '.png'], ...
        'Resolution', 300, ...
        'BackgroundColor', 'white');

    fprintf('\nMatched equilibria: %d\n', numel(shiftKm));

    fprintf('Figure saved to:\n%s\n', outputDir);

end