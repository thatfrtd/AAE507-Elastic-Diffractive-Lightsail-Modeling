function PLOT_reflective_diffractive_shapes(resultFile)
% PLOT_REFLECTIVE_DIFFRACTIVE_SHAPES - Compare reflective and NNA elastic shapes at 1 AU.
% Uses saved corrected equilibrium results without recomputing the solution.
%
% Input:
%     resultFile - Path to elastic_equilibrium_results.mat. Defaults to
%                  the corrected n=14 results relative to the repository.
%
% Outputs:
%     None. Saves a separate two-panel FIG and PNG beside the input MAT file.
%     NNA is labeled Diffractive. All displacements and colors remain in
%     physical units, with a 100x vertical display exaggeration.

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

    sc = "1AU";
    ids = ["Reflective", "NNA_HQ_Hermite"];
    labels = ["Reflective", "Diffractive"];
    savedScenarios = string({out.results.scenario});
    savedIDs = string({out.results.caseID});
    indices = zeros(1, numel(ids));
    for j = 1:numel(ids)
        idx = find(savedScenarios == sc & savedIDs == ids(j));
        assert(isscalar(idx), 'Expected exactly one 1 AU result for %s.', ids(j));
        indices(j) = idx;
    end
    R = out.results(indices);
    dirName = fileparts(char(resultFile));
    local_plot_shapes(R, labels, out.mesh, out.n, dirName);
end

function local_plot_shapes(R, labels, mesh, n, dirName)
% Plot both saved shapes with common physical displacement and color limits.
    nw = (n + 1) ^ 2;
    W = cat(2, R.q_full);
    W = W(1:nw, :);
    lo = min(W, [], 'all');
    hi = max(W, [], 'all');
    if hi <= lo
        hi = lo + 1e-9;
    end

    % Use common physical displacement limits and 100x vertical exaggeration.
    f = figure('Color', 'w', 'Name', '1 AU reflective and diffractive elastic shapes', ...
        'Position', [80 80 1600 650]);
    tl = tiledlayout(f, 1, 2, ...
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
            char(labels(j)), max(abs([R(j).minW, R(j).maxW]))), ...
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
    title(tl, '1 AU | Elastic shapes, vertical scale $100\times$', ...
        'Interpreter', 'latex', 'Color', 'k', 'FontSize', 22, ...
        'FontWeight', 'bold');
    local_save(f, dirName, '1AU_elastic_shapes_reflective_diffractive');
end

function local_save(f, dirName, name)
% Write MATLAB figure and PNG under the original output names.
    savefig(f, fullfile(dirName, [name '.fig']));
    exportgraphics(f, fullfile(dirName, [name '.png']), 'Resolution', 250);
end

