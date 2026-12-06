function PLOT_flexible_subl1_equilibria(resultFile, earthMode, earthScale)
% PLOT_FLEXIBLE_SUBL1_EQUILIBRIA - Plot saved rigid and flexible artificial orbital equilibria.
% Generates spatial views, coordinate projections, incidence-colored
% close-ups, optical-coefficient comparisons and matched position shifts.
%
% Inputs:
%     resultFile - MAT file containing the equilibrium out structure with
%                  spatial roots for all four optical cases. If omitted,
%                  uses the pilot results path relative to pwd.
%     earthMode  - "marker" for Earth center markers, or "globe" (default)
%                  to also generate equal-scale views with an Earth sphere.
%     earthScale - Display-only Earth radius multiplier (default: 25).
%
% Outputs:
%     No return value. FIG and PNG files are saved in the comparison
%     subfolder beside resultFile; existing filenames are overwritten.
%
% Coordinates are normalized by R0; matched separations are in km.
% No equilibrium search or interpolation of roots is performed.

    %% Inputs and saved results
    if nargin < 1 || isempty(resultFile)
        resultFile = fullfile(pwd, 'FlexibleSubl1Results', 'rigid-v1.4', 'pilot', 'n14', ...
            'equilibrium_results.mat');
    end
    if nargin < 2 || isempty(earthMode)
        earthMode = "globe";
    end
    if nargin < 3 || isempty(earthScale)
        earthScale = 25;
    end
    assert(ismember(string(earthMode), ["marker", "globe"]), 'Use marker or globe.');
    validateattributes(earthScale, {'numeric'}, {'scalar', 'positive', 'finite'});
    assert(isfile(resultFile), 'Saved equilibrium MAT file not found.');
    S = load(resultFile, 'out');
    assert(isfield(S, 'out') && isstruct(S.out) && isscalar(S.out) && ...
        all(isfield(S.out, {'roots', 'collinear', 'Omega', 'R0', 'indirect'})), ...
        'MAT file must contain the saved equilibrium out structure.');
    O = S.out;
    T = O.roots;
    C0 = O.collinear;
    assert(istable(T) && ~isempty(T), 'Use the saved pilot/near/full MAT, not collinear-only.');
    assert(all(ismember({'x', 'y', 'z', 'caseID', 'model', 'theta_deg', 'phi_deg', 'R_over_R0', ...
        'etaRadial', 'etaTangential', 'etaCross', 'trimNorm_Nm', 'maxAbsW_m'}, ...
        T.Properties.VariableNames)), 'Unexpected roots schema.');
    T.caseID = string(T.caseID);
    T.model = string(T.model);
    if ~isempty(C0)
        C0.caseID = string(C0.caseID);
        C0.model = string(C0.model);
    end
    folder = fullfile(fileparts(char(resultFile)), 'ComparisonFigures_v1_1');
    if ~isfolder(folder)
        mkdir(folder);
    end
    ids = ["Reflective", "NNA_HQ_Hermite", "HQ_G_m30_m1", "HQ_G_global"];
    names = ["Reflective", "NNA", "G[-30,-1]", "G global"];
    % Same identity palette as the rigid equilibrium plotting functions.
    colors = [.30 .32 .35; 0 .34 .70; .78 .27 .04; .48 .17 .62];
    assert(all(ismember(ids, unique(T.caseID))), 'Expected all four optical cases.');
    % Use actual saved orbital convention, exactly as in solver v1.0.

    %% Classical L1 and reflective reference positions
    aS = 132712440017.99 * 1e9 / (O.Omega ^ 2 * O.R0 ^ 3);
    aE = 398600.4415 * 1e9 / (O.Omega ^ 2 * O.R0 ^ 3);
    L1 = fzero(@(x)x - aS / x ^ 2 + aE / (1 - x) ^ 2 - O.indirect * aE, [.9 .99999]);
    if ~isempty(C0)
        b = C0.caseID == ids(1) & C0.model == "Rigid" & abs(C0.theta_deg) < 1e-5;
        c = C0.caseID == ids(1) & C0.model == "Flexible" & abs(C0.theta_deg) < 1e-5;
        assert(any(b) && any(c), 'Missing reflective radial anchors.');
        xMirror = [C0.R_over_R0(find(b, 1)), C0.R_over_R0(find(c, 1))];
    else
        xMirror = nan(1, 2);
        for k = 1:2
            m = ["Rigid", "Flexible"];
            b = T.caseID == ids(1) & T.model == m(k) & abs(T.theta_deg) < 1e-5 & abs(T.y) < 1e-7 & abs(T.z) < 1e-7;
            assert(any(b), 'Missing reflective radial anchor.');
            xMirror(k) = T.x(find(b, 1));
        end
    end
    fprintf('Classical L1 = %.10f; reflective rigid/flexible anchors %.10f / %.10f\n', L1, xMirror);
    % Common independent axes: do not amplify roundoff on planar cases.

    %% Shared coordinate limits
    xx = [T.x; 1; L1; xMirror(:)];
    if ~isempty(C0)
        xx = [xx; C0.R_over_R0];
    end
    lo = min(xx);
    hi = max(xx);
    dx = max(hi - lo, .01);
    xl = [lo-.07*dx, hi+.07*dx];
    yl = 1.15 * max([abs(T.y); .001]) * [-1 1];
    zl = 1.15 * max([abs(T.z); .001]) * [-1 1];
    % All-grating projections plus individual grating vs reflective projections.

    %% All-membrane and pairwise comparisons
    for group = 0:3
        if group == 0
            sel = 1:4;
            tag = 'all';
            ttl = 'All membranes';
        else
            sel = [1 group+1];
            tag = char(names(group + 1));
            tag = regexprep(tag, '[^a-zA-Z0-9]+', '_');
            ttl = names(group + 1) + " vs reflective";
        end
        f = figure('Color', 'w', 'Position', [80 80 1450 670]);
        L = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        for k = 1:2
            ax = nexttile(L);
            draw(ax, T, C0, ids, names, colors, sel, L1, xMirror, false, earthScale, O.R0, false);
            xlim(ax, xl);
            ylim(ax, yl);
            zlim(ax, zl);
            ax.DataAspectRatioMode = 'auto';
            ax.PlotBoxAspectRatioMode = 'auto';
            if k == 1
                view(ax, 2);
                ax.ZAxis.Visible = 'off';
                title(ax, '(a) In-plane projection');
            else
                view(ax, 0, 0);
                ax.YAxis.Visible = 'off';
                title(ax, '(b) Out-of-plane projection');
            end
        end
        lg = legend(ax, 'Interpreter', 'none', 'NumColumns', 3, 'FontSize', 11);
        lg.Layout.Tile = 'south';
        sgtitle(L, ttl + " | independent coordinate scales", 'Color', 'k', 'Interpreter', 'none');
        saveplot(f, folder, ['projections_' tag]);
        f = figure('Color', 'w', 'Position', [80 60 1100 850]);
        ax = axes(f);
        draw(ax, T, C0, ids, names, colors, sel, L1, xMirror, false, earthScale, O.R0, false);
        xlim(ax, xl);
        ylim(ax, yl);
        zlim(ax, zl);
        pbaspect(ax, [1.3 1 1.1]);
        view(ax, 40, 23);
        title(ax, ttl + " | independent coordinate scales", 'Interpreter', 'none');
        legend(ax, 'Location', 'southoutside', 'NumColumns', 3, 'Interpreter', 'none');
        saveplot(f, folder, ['spatial_' tag]);
        if string(earthMode) == "globe"
            f = figure('Color', 'w', 'Position', [80 60 1100 850]);
            ax = axes(f);
            draw(ax, T, C0, ids, names, colors, sel, L1, xMirror, true, earthScale, O.R0, false);
            re = earthScale * 6378137 / O.R0;
            xx2 = [xx; 1+re; 1-re];
            span = 1.18 * max([(max(xx2)-min(xx2)), 2*max(abs(yl)), 2*max(abs(zl)), 2*re]);
            xc = mean([min(xx2), max(xx2)]);
            xlim(ax, xc + span / 2 * [-1 1]);
            ylim(ax, span / 2 * [-1 1]);
            zlim(ax, span / 2 * [-1 1]);
            daspect(ax, [1 1 1]);
            view(ax, 40, 23);
            title(ax, ttl + " | equal physical scales", 'Interpreter', 'none');
            legend(ax, 'Location', 'southoutside', 'NumColumns', 3, 'Interpreter', 'none');
            saveplot(f, folder, ['spatial_globe_' tag]);
        end
    end
    % Close-ups: incidence color, same rigid/flexible marker semantics.

    %% Incidence-colored close-ups
    for j = 2:4
        f = figure('Color', 'w', 'Position', [80 60 1100 810]);
        ax = axes(f);
        draw(ax, T, C0, ids, names, colors, [1 j], L1, xMirror, false, earthScale, O.R0, true);
        view(ax, 40, 23);
        a = T.caseID == ids(j);
        cx = [T.x(a); 1; L1];
        d = max((max(cx) - min(cx)), .005);
        xlim(ax, [min(cx)-.08*d, max(cx)+.08*d]);
        ylim(ax, 1.15 * max([abs(T.y(a)); .001]) * [-1 1]);
        zlim(ax, 1.15 * max([abs(T.z(a)); .001]) * [-1 1]);
        % Reflective points outside the close-up are intentionally clipped.
        colormap(ax, parula(256));
        clim(ax, [-90 90]);
        cb = colorbar(ax);
        cb.Label.String = '$\theta$ [deg]';
        cb.Label.Interpreter = 'latex';
        title(ax, names(j) + " | incidence-colored close-up (independent scales)", 'Interpreter', ...
            'none');
        legend(ax, 'Location', 'southoutside', 'NumColumns', 3, 'Interpreter', 'none');
        saveplot(f, folder, ['closeup_' num2str(j)]);
    end
    % Accepted optical coefficients only (whole optical craft / membrane area).
    f = figure('Color', 'w', 'Position', [80 80 1200 800]);
    L = tiledlayout(f, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    for j = 2:4
        ax = nexttile(L);
        hold(ax, 'on');
        style(ax);
        for g = [1 j]
            for k = 1:2
                m = ["Rigid", "Flexible"];
                a = T.caseID == ids(g) & T.model == m(k);
                v = hypot(T.etaTangential(a), T.etaCross(a));
                if k == 1
                    scatter(ax, T.etaRadial(a), v, 42, colors(g, :), 'o', 'LineWidth', 1.2, ...
                        'DisplayName', names(g) + " rigid");
                else
                    scatter(ax, T.etaRadial(a), v, 22, colors(g, :), 'filled', 'DisplayName', ...
                        names(g) + " flexible");
                end
            end
        end
        xlabel(ax, '$\eta_r$', 'Interpreter', 'latex');
        ylabel(ax, '$\eta_T$', 'Interpreter', 'latex');
        title(ax, names(j) + " vs reflective", 'Interpreter', 'none');
        legend(ax, 'Location', 'best', 'Interpreter', 'none');
    end
    ax = nexttile(L);
    hold(ax, 'on');
    style(ax);
    for j = 1:4
        a = T.caseID == ids(j) & T.model == "Flexible";
        scatter(ax, T.etaRadial(a), hypot(T.etaTangential(a), T.etaCross(a)), 24, colors(j, :), ...
            'filled', 'DisplayName', names(j));
    end
    xlabel(ax, '$\eta_r$', 'Interpreter', 'latex');
    ylabel(ax, '$\eta_T$', 'Interpreter', 'latex');
    title(ax, 'All flexible membranes');
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
    sgtitle(L, 'Accepted equilibrium optical coefficients');
    saveplot(f, folder, 'optical_comparison');
    % Position shifts on log scale: no arbitrary deletion of large shifts.
    if isfield(O, 'matches') && ~isempty(O.matches)
        U = O.matches;
        f = figure('Color', 'w', 'Position', [80 80 1050 600]);
        ax = axes(f);
        hold(ax, 'on');
        style(ax);
        for j = 1:4
            a = string(U.caseID) == ids(j) & U.mutualNearest & isfinite(U.positionShift_R0) & U.positionShift_R0 > 0;
            scatter(ax, T.R_over_R0(U.flexRow(a)), U.positionShift_R0(a) * O.R0 / 1000, 30, ...
                colors(j, :), 'filled', 'DisplayName', names(j));
        end
        set(ax, 'YScale', 'log');
        xlabel(ax, '$R/R_0$', 'Interpreter', 'latex');
        ylabel(ax, 'Matched spatial separation [km]');
        title(ax, 'Same sampled attitude, mutual nearest position (not branch proof)');
        legend(ax, 'Location', 'best', 'Interpreter', 'none');
        saveplot(f, folder, 'position_shifts_log');
    end
    fprintf('Saved plot-only comparisons in %s\n', folder);
end

function draw(ax, T, C0, ids, names, colors, sel, L1, xMirror, globe, scale, R0, angleColor)
% Draw one set of saved equilibria and the reference markers on the specified axes.
    hold(ax, 'on');
    style(ax);
    ax.Projection = 'orthographic';
    for g = sel
        for k = 1:2
            m = ["Rigid", "Flexible"];
            a = T.caseID == ids(g) & T.model == m(k);
            Q = T(a, :);
            xyz = [Q.x, Q.y, Q.z];
            xyz(abs(xyz) < 1e-12) = 0;
            if angleColor && g ~= 1
                [~, ii] = unique([round(xyz/1e-9), Q.theta_deg], 'rows', 'stable');
                cc = Q.theta_deg(ii);
            else
                [~, ii] = unique(round(xyz / 1e-9), 'rows', 'stable');
                cc = colors(g, :);
            end
            xyz = xyz(ii, :);
            if k == 1
                scatter3(ax, xyz(:, 1), xyz(:, 2), xyz(:, 3), 52, cc, 'o', 'LineWidth', 1.3, ...
                    'DisplayName', names(g) + " rigid");
            else
                scatter3(ax, xyz(:, 1), xyz(:, 2), xyz(:, 3), 24, cc, 'filled', 'DisplayName', ...
                    names(g) + " flexible");
            end
        end
        % Refined flexible and rigid collinear roots, distinct from spatial samples.
        if ~isempty(C0) && g ~= 1
            a = C0.caseID == ids(g) & C0.model == "Rigid";
            r = C0.R_over_R0(a);
            plot3(ax, r, zeros(size(r)), zeros(size(r)), 'o', 'LineStyle', 'none', 'MarkerSize', 10, ...
                'MarkerEdgeColor', colors(g, :), 'LineWidth', 1.2, 'HandleVisibility', 'off');
            a = C0.caseID == ids(g) & C0.model == "Flexible";
            r = C0.R_over_R0(a);
            plot3(ax, r, zeros(size(r)), zeros(size(r)), 'o', 'LineStyle', 'none', 'MarkerSize', 7, ...
                'MarkerFaceColor', colors(g, :), 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
        end
        if g ~= 1
            a = T.caseID == ids(g) & T.model == "Flexible" & abs(T.theta_deg) < 1e-10 & abs(T.phi_deg) < 1e-10;
            Q = T(a, :);
            if ~isempty(Q)
                plot3(ax, Q.x, Q.y, Q.z, 'd', 'LineStyle', 'none', 'MarkerSize', 7, ...
                    'MarkerFaceColor', colors(g, :), 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
            end
        end
    end
    if ~isempty(C0) && any(sel ~= 1)
        plot3(ax, nan, nan, nan, 'o', 'LineStyle', 'none', 'MarkerSize', 9, 'MarkerEdgeColor', 'k', ...
            'DisplayName', 'Refined collinear roots');
    end
    plot3(ax, nan, nan, nan, 'd', 'LineStyle', 'none', 'MarkerSize', 7, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', 'k', 'DisplayName', 'Normal incidence (grating color)');
    plot3(ax, xMirror(1), 0, 0, 's', 'LineStyle', 'none', 'MarkerSize', 11, 'MarkerEdgeColor', 'k', ...
        'LineWidth', 1.3, 'DisplayName', 'Reflective sub-L1 rigid');
    plot3(ax, xMirror(2), 0, 0, 's', 'LineStyle', 'none', 'MarkerSize', 7, 'MarkerFaceColor', ...
        [.30 .32 .35], 'MarkerEdgeColor', 'k', 'DisplayName', 'Reflective sub-L1 flexible');
    plot3(ax, L1, 0, 0, 'd', 'LineStyle', 'none', 'MarkerSize', 10, 'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'w', 'DisplayName', 'Classical L1');
    if globe
        helper = which('plot_Earth_nd_SEsyn');
        tex = which('Earth_texturemap.jpg');
        if isempty(tex) && isfile('Earth_texturemap.jpg')
            tex = fullfile(pwd, 'Earth_texturemap.jpg');
        end
        if ~isempty(helper) && ~isempty(tex)
            axes(ax);
            old = pwd;
            clean = onCleanup(@()cd(old));
            cd(fileparts(tex));
            h = plot_Earth_nd_SEsyn(48, 0, scale * 1.49597870700e11 / R0);
            clear clean
            mu = 398600.435507 / (398600.435507 + 1.32712440041279419e11);
            h.XData = h.XData + mu;
            h.HandleVisibility = 'off';
        else
            warning('Original Earth helper/texture not on path; plotting untextured Earth.');
            [x, y, z] = sphere(48);
            r = scale * 6378137 / R0;
            surf(ax, 1 + r * x, r * y, r * z * 6356752.1736 / 6378137, 'FaceColor', [.05 .55 .48], ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
        plot3(ax, nan, nan, nan, 'o', 'MarkerFaceColor', [.05 .55 .48], 'MarkerEdgeColor', 'k', ...
            'LineStyle', 'none', 'DisplayName', sprintf('Earth (%gx radius)', scale));
    else
        scatter3(ax, 1, 0, 0, 90, [.05 .55 .48], 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', ...
            'Earth center');
        ax.SortMethod = 'childorder';
    end
    xlabel(ax, '$x/R_0$', 'Interpreter', 'latex');
    ylabel(ax, '$y/R_0$', 'Interpreter', 'latex');
    zlabel(ax, '$z/R_0$', 'Interpreter', 'latex');
end

function style(ax)
% Apply the common axis styling.
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 16, 'LineWidth', 1.1, 'XColor', 'k', 'YColor', ...
        'k', 'ZColor', 'k', 'Color', 'w');
    grid(ax, 'on');
    box(ax, 'on');
end

function saveplot(f, d, n)
% Save the figure and raster export using the existing names and resolution.
    savefig(f, fullfile(d, [n '.fig']));
    exportgraphics(f, fullfile(d, [n '.png']), 'Resolution', 220);
end
