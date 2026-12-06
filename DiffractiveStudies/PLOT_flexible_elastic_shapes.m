function PLOT_flexible_elastic_shapes(resultFile, scenarios)
% PLOT_FLEXIBLE_ELASTIC_SHAPES - Plot saved elastic equilibrium shapes.
% Reads the finite-element mesh and physical nodal displacements from a
% corrected equilibrium result file. No equilibrium or optical solve occurs.
%
% Inputs:
%     resultFile - Path to elastic_equilibrium_results.mat. Defaults to
%                  the corrected n=14 results relative to the repository.
%     scenarios  - "1AU", "subL1", or both (default: "1AU").
%
% Outputs:
%     None. Saves FIG and PNG files alongside the input MAT file, replacing
%     existing elastic-shape figures with the same names. Displacement and
%     color scales are physical; vertical display exaggeration is 100x.

    if nargin < 1 || isempty(resultFile)
        root = fileparts(fileparts(mfilename('fullpath')));
        resultFile = fullfile(root, 'FlexibleEquilibriumResults', ...
            'v1_3_corrected', 'n14', 'elastic_equilibrium_results.mat');
    end
    assert(isfile(resultFile), 'Result file not found: %s', resultFile);
    S = load(resultFile, 'out');
    assert(isfield(S, 'out'), 'MAT file must contain the equilibrium output struct.');
    out = S.out;
    assert(isstruct(out) && all(isfield(out, ...
        {'transportMode', 'results', 'mesh', 'n'})), ...
        'Expected saved flexible elastic equilibrium results.');
    assert(strcmp(out.transportMode, 'corrected'), ...
        'Use results from the corrected dynamics.');
    assert(isstruct(out.results) && ~isempty(out.results) && ...
        all(isfield(out.results, {'scenario', 'caseID', 'q_full', 'minW', 'maxW'})), ...
        'Missing elastic shape data.');

    available = unique(string({out.results.scenario}), 'stable');
    if nargin < 2 || isempty(scenarios)
        scenarios = "1AU";
    end
    scenarios = string(scenarios(:));
    assert(all(ismember(scenarios, available)), ...
        'Requested scenario is not present in the saved results.');
    dirName = fileparts(char(resultFile));
    for k = 1:numel(scenarios)
        local_plot_shapes(out.results, scenarios(k), out.mesh, out.n, dirName);
    end
end

function local_plot_shapes(results, sc, mesh, n, dirName)
% Plot the saved elastic shapes for one scenario.
    R = results(string({results.scenario}) == sc);
    nw = (n + 1) ^ 2;
    W = cat(2, R.q_full);
    W = W(1:nw, :);
    lo = min(W, [], 'all');
    hi = max(W, [], 'all');
    if hi <= lo
        hi = lo + 1e-9;
    end

    % Use common physical displacement limits and 100x vertical exaggeration.
    f = figure('Color', 'w', 'Name', char(sc + " elastic shapes"), ...
        'Position', [80 80 1600 1050]);
    tl = tiledlayout(f, ceil(numel(R) / 2), 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');

    for j = 1:numel(R)
        ax = nexttile(tl);
        patch(ax, 'Faces', mesh.t', 'Vertices', [mesh.p', W(:, j)], ...
            'FaceVertexCData', W(:, j), 'FaceColor', 'interp', ...
            'EdgeColor', [.35 .35 .35], 'LineWidth', .25);
        view(ax, 35, 25);
        grid(ax, 'on');
        box(ax, 'on');
        axis(ax, 'tight');
        daspect(ax, [1 1 .01]);
        zlim(ax, [lo hi]);
        clim(ax, [lo hi]);
        set(ax, 'FontSize', 18, 'Color', 'w', ...
            'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
            'TickLabelInterpreter', 'latex');
        zticks(ax, linspace(lo, hi, 3));
        ztickformat(ax, '%.2f');
        xlabel(ax, '$x$ [m]', 'Interpreter', 'latex', ...
            'Color', 'k', 'FontSize', 18);
        ylabel(ax, '$y$ [m]', 'Interpreter', 'latex', ...
            'Color', 'k', 'FontSize', 18);
        zlabel(ax, '$w$ [m]', 'Interpreter', 'latex', ...
            'Color', 'k', 'FontSize', 18);
        title(ax, sprintf('%s: $\\max |w| = %.3f\\,\\mathrm{m}$', ...
            local_label(R(j).caseID), max(abs([R(j).minW, R(j).maxW]))), ...
            'Interpreter', 'latex', 'Color', 'k', 'FontSize', 20);
    end

    colormap(f, parula(256));
    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.Label.String = '$w$ [m]';
    cb.Label.Interpreter = 'latex';
    cb.TickLabelInterpreter = 'latex';
    cb.Label.FontSize = 20;
    cb.Label.Color = 'k';
    cb.FontSize = 18;
    cb.Color = 'k';
    if sc == "1AU"
        scenarioLabel = '1 AU';
    else
        scenarioLabel = 'sub-$L_1$';
    end
    title(tl, [scenarioLabel ' | Elastic shapes, vertical scale $100\times$'], ...
        'Interpreter', 'latex', 'Color', 'k', 'FontSize', 22, ...
        'FontWeight', 'bold');
    local_save(f, dirName, char(sc + "_elastic_shapes"));

end

function s = local_label(id)
% Shorten the grating identifier for display only.
    s = char(erase(erase(string(id), "HQ_"), "_Hermite"));
    s = strrep(s, '_', '\_');
end

function local_save(f, dirName, name)
% Write MATLAB figure and PNG under the original output names.
    savefig(f, fullfile(dirName, [name '.fig']));
    exportgraphics(f, fullfile(dirName, [name '.png']), 'Resolution', 250);
end

