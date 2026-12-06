function out = RUN_flexible_optical_studies(fitFiles, n)
% RUN_FLEXIBLE_OPTICAL_STUDIES - Verify optical force coupling and evaluate prescribed deformations.
% Solves the reflective circular equilibrium, checks the optical adapter
% against the reference equations, and scales the equilibrium shape to
% compare membrane forces and torques across optical models.
%
% Inputs:
%     fitFiles - Hermite force MAT paths; empty for reflective-only tests.
%     n        - Even mesh discretization (default: 14).
%
% Output:
%     out - Reflective equilibrium state, residuals, mesh mask and table
%           of prescribed-deformation force and moment results.
%
% Uses the uncorrected reference dynamics. The prescribed grating shapes
% are not elastic equilibria. Results and figures are saved to disk.

    %% Inputs and defaults
    if nargin < 1
        fitFiles = strings(0, 1);
    end
    if nargin < 2
        n = 14;
    end
    validateattributes(n, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'integer', '>=', 2});
    assert(mod(n, 2) == 0, 'n must be an even mesh discretization.');
    fitFiles = string(fitFiles);
    fitFiles = fitFiles(:);
    assert(all(isfile(fitFiles)), 'One or more requested surrogate files are missing.');

    %% Reference structure and reduced dynamics
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(root));
    assert(isfile(fullfile(root, 'reference_prob_data.mat')), 'Install into repository root.');
    old = pwd;
    cleanup = onCleanup(@()cd(old));  %#ok<NASGU>
    cd(root);
    S = load('reference_prob_data.mat', 'ref');
    ref = S.ref;
    mu = 132712440017.99;
    sun = zeros(3, 1);
    zero = zeros(4, 1);
    mesh = construct_mesh(n, ref.L);
    [K, ~] = assemble_stiffness_matrix(n, mesh, ref);
    [M, ~] = assemble_mass_matrix(n, mesh, ref, 'consistent');
    % Exactly the original three constraints, without a Simulink dependency.
    mask = true(size(M, 1), 1);
    nw = (n + 1) ^ 2;
    mask(6 + [n^2/2+n+1, nw+n/2+1, nw+n+n/2+2]) = false;
    K = K(mask, mask);
    M = M(mask, mask);
    D = assemble_damping_matrix(K, M, ref.zeta);
    N = size(M, 1);
    ne = N - 6;
    refFcn = @(x)reference_EoM(0, x, zero, zero, K, M, D, n, mesh, ref, mu, sun, mask);
    newFcn = @(x, opt)reference_EoM_optical(0, x, zero, zero, K, M, D, n, mesh, ref, mu, sun, mask, opt);
    mirror = initialize_diffractive_srp(mesh, ref, [], 'Mode', 'reflective');

    %% Optical adapter verification
    fprintf('\n--- Independent adapter unit tests ---\n');
    test_diffractive_srp;
    % Solve circular relative equilibrium, not the nonzero Euler angle rates.

    %% Reflective circular equilibrium
    OmK = sqrt(mu / (ref.r_0 * 1e-3) ^ 3);
    rho = [0; 0; ref.r_0];
    g = OmK ^ 2 * ref.r_0;
    state = @(z)[rho; zeros(3, 1); z(2:end); ref.r_0*OmK*z(1); 0; 0; 0; OmK*z(1); 0; zeros(ne, 1)];
    Se = M(7:end, 7:end) - M(7:end, 1:6) * (M(1:6, 1:6) \ M(1:6, 7:end));
    Kee = K(7:end, 7:end);
    res = @(z)local_res(refFcn(state(z)), N, g, Kee, Se);
    opts = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-11, 'StepTolerance', ...
        1e-11, 'MaxIterations', 100, 'MaxFunctionEvaluations', max(5000, 20 * (ne + 1)));
    [z, r, flag] = fsolve(res, [1; zeros(ne, 1)], opts);
    assert(flag > 0 && norm(r, inf) < 1e-7, ...
        'Reflective equilibrium did not converge. Flag %d, scaled residual %.3g.', flag, norm(r, inf));
    x = state(z);
    xd = refFcn(x);
    q = zeros(numel(mask) - 6, 1);
    q(mask(7:end)) = z(2:end);
    % Check all non-Euler derivatives, including components omitted in fsolve.
    assert(norm(xd(1:3), inf) < 1e-7 && norm(xd(7:N), inf) < 1e-12 && ...
        norm(xd(N + 1:end), inf) < 1e-8, 'Omitted equilibrium derivatives are nonzero.');
    corner = [1, n+1, nw-n, nw];
    edge = [n/2+1, nw-n/2, n/2*(n+1)+1, n/2*(n+1)+n+1];
    fprintf('Omega=%.15g rad/s; corners=%s m; edges=%s m\n', OmK * z(1), mat2str(q(corner).', 8), ...
        mat2str(q(edge).', 8));
    fprintf('Equilibrium residual %.3g; max acceleration %.3g\n', norm(r, inf), ...
        norm(xd(N + 1:end), inf));
    % Compare original EoM, unchanged new default, and adapter mirror away from
    % normal as well as at the equilibrium. The latter may differ by roundoff.

    %% Independent force and dynamics regression
    probe = x;
    probe(1:3) = ref.r_0 * [.13; .09; 1];
    probe(7:N) = .65 * x(7:N);
    for X = {x, probe}
        a = refFcn(X{1});
        b = newFcn(X{1}, []);
        c = newFcn(X{1}, mirror);
        assert(norm(a - b, inf) <= 1e-12 * max(1, norm(a, inf)), 'Default EoM regression failed.');
        assert(norm(a - c, inf) <= 1e-9 * max(1, norm(a, inf)), ...
            'Reflective adapter EoM regression failed.');
        qx = zeros(size(q));
        qx(mask(7:end)) = X{1}(7:N);
        [~, dd] = compute_element_srp(X{1}(1:3), qx, mirror);
        nh = sail_normals(mesh.t, qx, mesh.tri_n_1, mesh.tri_n_2, mesh.tri_n_3, mesh.tri_n_cons);
        assert(max(abs(nh - dd.n), [], 'all') < 1e-11, 'Normal orientation mismatch.');
        ff = basic_SRP(X{1}(1:3) + mesh.tc, nh, (ref.L / n) ^ 2 / 2, ref.S_0, ref.r_0);
        assert(max(abs(ff - dd.S .* dd.n .* (2 * dd.k_g(3, :) .^ 2) .* mirror.A0 / mirror.c), [], ...
            'all') < 1e-13, 'Element mirror regression failed.');
    end
    fprintf('PASS: native and adapter reflective EoM; element normal/force comparison.\n');

    %% Prescribed deformation sweeps and export
    outputDir = fullfile(root, 'FlexibleOpticalResults');
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    out = struct('version', '1.0', 'n', n, 'omega', OmK * z(1), 'x_eq', x, 'q_ref', q, 'mask', mask, ...
        'residual', r, 'xdot', xd, 'cases', []);
    [status, sha] = system('git rev-parse HEAD');
    if status == 0
        out.gitCommit = strtrim(sha);
    end
    plot_sail_surface(mesh, z(2:end), n, scaler = 1, title = "Reflective circular equilibrium");
    gamma = [0 .25 .5 1 2];
    % Each grating loaded only once, then released before next case.
    T = local_sweep(rho, q, mirror, gamma, 'Reflective');
    out.cases = T;
    for j = 1:numel(fitFiles)
        opt = initialize_diffractive_srp(mesh, ref, fitFiles(j), 'Mode', 'hermite');
        assert(isfield(opt.fit, 'normalization') && strcmp(opt.fit.normalization, 'c*F/(S*A)'), ...
            'Unexpected force normalization.');
        [~, id] = fileparts(fitFiles(j));
        % Flat integrated membrane force versus independent uniform normal atlas
        % evaluation. Centroid incidence differs from normal by O(L/AU).
        [F, ~, ~, d] = compute_diffractive_srp(rho, zeros(size(q)), opt);
        e0 = eval_diffractive_hermite(opt.fit, 0, 0);
        F0 = ref.S_0 / mirror.c * ref.L ^ 2 * e0;
        assert(norm(F - F0, inf) <= 1e-7 * ref.S_0 / mirror.c * ref.L ^ 2, ...
            'Flat force normalization/frame check failed.');
        fprintf('PASS: %s flat eta=%s; max local theta %.3g deg\n', id, mat2str(e0.', 8), ...
            max(abs(d.thetaDeg)));
        % Check actual diffractive EoM insertion against independent assembled
        % optical loads at the reflective reference state (not an equilibrium
        % for the diffractive model in general).
        [Fd, Md, Qd] = compute_diffractive_srp(rho, q, opt);
        [Fr, Mr, Qr] = compute_diffractive_srp(rho, q, mirror);
        delta = M \ [Fd-Fr; Md-Mr; Qd(mask(7:end))-Qr(mask(7:end))];
        aa = newFcn(x, opt);
        bb = newFcn(x, mirror);
        assert(norm(aa(1:N) - bb(1:N), inf) < 1e-12 && ...
            norm(aa(N + 1:end) - bb(N + 1:end) - delta, inf) <= 1e-10 + 1e-8 * norm(delta, inf), ...
            'Diffractive EoM insertion check failed.');
        fprintf('PASS: %s diffractive acceleration/load insertion.\n', id);
        T = local_sweep(rho, q, opt, gamma, char(id));
        out.cases = [out.cases; T];  %#ok<AGROW>
        clear opt d
    end
    writetable(out.cases, fullfile(outputDir, 'prescribed_deformation.csv'));
    save(fullfile(outputDir, 'flexible_optical_results.mat'), 'out');
    local_plot(out.cases, outputDir);
    disp(out.cases);
    fprintf('Results: %s\n', outputDir);
end

function r = local_res(xd, N, g, Kee, Se)
% Radial acceleration / gravity; elastic stiffness-based correction in SI.
    r = [xd(N+3)/g; Kee\(Se*xd(N+7:end))];
end

function T = local_sweep(rho, q, opt, gamma, id)
% Evaluate the same reference shape multiplied by each prescribed scale factor.
    T = table();
    for a = gamma
        [F, M, Q, d] = compute_diffractive_srp(rho, a * q, opt);
        forceScale = opt.S0 / opt.c * sum(opt.A0);
        row = table(string(id), a, F(1), F(2), F(3), norm(F(1:2)), F(1) / forceScale, F(2) / ...
            forceScale, F(3) / forceScale, M(1), M(2), M(3), d.deltaM(1), d.deltaM(2), d.deltaM(3), ...
            max(abs(d.thetaDeg)), max(d.areaRatio - 1), norm(Q, inf), 'VariableNames', ...
            {'caseID', 'gamma', 'Fx_N', 'Fy_N', 'Fz_N', 'Ftrans_N', 'etaX', 'etaY', 'etaZ', 'Mx_Nm', ...
            'My_Nm', 'Mz_Nm', 'deltaMx_Nm', 'deltaMy_Nm', 'deltaMz_Nm', 'maxAbsTheta_deg', ...
            'maxAreaIncrease', 'maxAbsQ_N'});
        T = [T; row];  %#ok<AGROW>
    end
end

function local_plot(T, dirName)
% Plot prescribed-deformation forces and moments; no new equilibrium calculation.
    ids = unique(T.caseID, 'stable');
    f = figure('Color', 'w', 'Name', 'Prescribed membrane deformation', 'Position', [100 100 1100 700]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact');
    vars = {'etaZ', 'etaX', 'etaY', 'maxAbsTheta_deg'};
    labs = {'$\eta_z$', '$\eta_x$', '$\eta_y$', '$\max |\theta_i|$ [deg]'};
    for k = 1:4
        ax = nexttile(tl);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'on');
        for j = 1:numel(ids)
            B = T(T.caseID == ids(j), :);
            plot(ax, B.gamma, B.(vars{k}), '-o', 'LineWidth', 1.6, 'DisplayName', char(ids(j)));
        end
        xlabel(ax, '$\gamma$', 'Interpreter', 'latex');
        ylabel(ax, labs{k}, 'Interpreter', 'latex');
        set(ax, 'FontSize', 14);
        if k == 1
            legend(ax, 'Location', 'best', 'Interpreter', 'none');
        end
    end
    savefig(f, fullfile(dirName, 'prescribed_deformation.fig'));
    exportgraphics(f, fullfile(dirName, 'prescribed_deformation.png'), 'Resolution', 200);
    f = figure('Color', 'w', 'Name', 'Membrane optical torque', 'Position', [100 100 1100 700]);
    tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact');
    vars = {'Mx_Nm', 'My_Nm', 'Mz_Nm', 'deltaMx_Nm', 'deltaMy_Nm', 'deltaMz_Nm'};
    labs = {'$M_x$ [N m]', '$M_y$ [N m]', '$M_z$ [N m]', '$\Delta M_x$ [N m]', '$\Delta M_y$ [N m]', ...
        '$\Delta M_z$ [N m]'};
    for k = 1:6
        ax = nexttile(tl);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'on');
        for j = 1:numel(ids)
            B = T(T.caseID == ids(j), :);
            plot(ax, B.gamma, B.(vars{k}), '-o', 'LineWidth', 1.6, 'DisplayName', char(ids(j)));
        end
        xlabel(ax, '$\gamma$', 'Interpreter', 'latex');
        ylabel(ax, labs{k}, 'Interpreter', 'latex');
        set(ax, 'FontSize', 14);
        if k == 1
            legend(ax, 'Location', 'best', 'Interpreter', 'none');
        end
    end
    savefig(f, fullfile(dirName, 'membrane_torque.fig'));
    exportgraphics(f, fullfile(dirName, 'membrane_torque.png'), 'Resolution', 200);
end
