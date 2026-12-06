function out = RUN_flexible_equilibrium_studies_v1_3(fitFiles, n, scenarios, transportMode)
% RUN_FLEXIBLE_EQUILIBRIUM_STUDIES_V1_3 - Compute Sun-facing elastic equilibria with selectable inertial transport.
% Solves the reflective circular relative equilibrium, then balances
% elastic acceleration for each grating at the same rigid kinematics.
% The grating solutions need not satisfy rigid translational or rotational
% balance.
%
% Inputs:
%     fitFiles      - Hermite force MAT paths; empty for reflective only.
%     n             - Even mesh discretization (default: 14).
%     scenarios     - Unique names selected from "1AU" and "subL1"
%                     (default: both).
%     transportMode - "corrected" (default) includes translational
%                     inertial transport in the elastic load balance;
%                     "legacy" uses the reference formulation.
%
% Output:
%     out - Equilibrium states, deformation profiles, optical loads,
%           residuals, free-fall diagnostic and summary table.
%
% Uses constant mass and stiffness matrices, reference areas and moment
% arms, and grooves along body +y. The diffractive sub-L1 cases use the
% reflective equilibrium radius. Results and figures are saved to disk.

    %% Inputs and defaults
    if nargin < 1
        fitFiles = strings(0, 1);
    end
    if nargin < 2 || isempty(n)
        n = 14;
    end
    if nargin < 3 || isempty(scenarios)
        scenarios = ["1AU", "subL1"];
    end
    if nargin < 4 || isempty(transportMode)
        transportMode = "corrected";
    end
    transportMode = string(transportMode);
    assert(isscalar(transportMode) && ismember(transportMode, ["corrected", "legacy"]), ...
        'transportMode must be corrected or legacy.');
    fitFiles = string(fitFiles(:));
    scenarios = string(scenarios(:));
    assert(all(isfile(fitFiles)), 'Missing surrogate file(s): %s', ...
        strjoin(fitFiles(~isfile(fitFiles)), ', '));
    assert(all(ismember(scenarios, ["1AU", "subL1"])) && ...
        numel(unique(scenarios)) == numel(scenarios), 'Choose unique scenarios 1AU and/or subL1.');
    validateattributes(n, {'numeric'}, {'real', 'finite', 'scalar', 'integer'});
    assert(isscalar(n) && n >= 2 && mod(n, 2) == 0, 'n must be a positive even integer.');

    %% Reference structure and reduced dynamics
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(root));
    assert(isfile(fullfile(root, 'reference_prob_data.mat')), 'Extract into repository root.');
    S = load(fullfile(root, 'reference_prob_data.mat'), 'ref');
    ref = S.ref;
    muS = 132712440017.99;
    muE = 398600.4415;
    R0 = ref.r_0;
    OmK = sqrt(muS / (R0 * 1e-3) ^ 3);
    zero = zeros(4, 1);
    mesh = construct_mesh(n, ref.L);
    nw = (n + 1) ^ 2;
    [K, ~] = assemble_stiffness_matrix(n, mesh, ref);
    [M, ~] = assemble_mass_matrix(n, mesh, ref, 'consistent');
    mask = true(size(M, 1), 1);
    mask(6 + [n^2/2+n+1, nw+n/2+1, nw+n+n/2+2]) = false;
    K = K(mask, mask);
    M = M(mask, mask);
    D = assemble_damping_matrix(K, M, ref.zeta);
    N = size(M, 1);
    ne = N - 6;
    eMask = mask(7:end);
    Kee = K(7:end, 7:end);
    Se = M(7:end, 7:end) - M(7:end, 1:6) * (M(1:6, 1:6) \ M(1:6, 7:end));
    KD = decomposition(Kee);
    g = OmK ^ 2 * R0;
    mirror = initialize_diffractive_srp(mesh, ref, [], 'Mode', 'reflective');
    opts = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-11, 'StepTolerance', ...
        1e-11, 'MaxIterations', 100, 'MaxFunctionEvaluations', max(5000, 30 * (ne + 1)), ...
        'FiniteDifferenceType', 'central');
    % Position along +z, body x along velocity, body +y along orbit angular momentum.
    makeState = @(R, Om, q)[0; 0; R; zeros(3, 1); q(:); R*Om; 0; 0; 0; Om; 0; zeros(ne, 1)];
    rawEOM = @(x, mu, src, opt)reference_EoM_optical(0, x, zero, zero, K, M, D, n, mesh, ref, mu, ...
        src, mask, opt);
    % Constant acceleration map. The extra term is a generalized load on the
    % elastic rows, not a direct acceleration added to those rows.
    transportMap = M \ [zeros(6, 3); M(7:end, 1:3)];
    EOM = @(x, mu, src, opt)local_transport(x, rawEOM(x, mu, src, opt), transportMap, transportMode);
    ctx = struct('N', N, 'ne', ne, 'mask', eMask, 'KD', KD, 'Se', Se, 'opts', opts, 'g', g, 'R0', R0, ...
        'OmK', OmK, 'corrTol', 1e-8, 'accelTol', 1e-9);

    %% Result storage
    outputDir = fullfile(root, 'FlexibleEquilibriumResults', char("v1_3_" + transportMode), ...
        sprintf('n%d', n));
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    out = struct('version', '1.3', 'transportMode', transportMode, 'n', n, 'mesh', mesh, 'mask', ...
        mask, 'gratingClockDeg', 0, 'scenarios', scenarios, 'fitFiles', fitFiles, 'results', [], ...
        'summary', table());
    [status, sha] = system(sprintf('git -C "%s" rev-parse HEAD', root));
    if status == 0
        out.gitCommit = strtrim(sha);
    end
    fprintf('\n=== Flexible elastic equilibrium v1.3 | n=%d | %s ===\n', n, transportMode);
    fprintf('Common attitude: Sun facing, +x periodicity, +y grooves. Reference arms/area.\n');
    fprintf('Exit flag 100 denotes converged stiffness-correction iteration (no fsolve).\n');
    checkpoint = fullfile(outputDir, 'elastic_equilibrium_partial.mat');
    % Mandatory gravity-only circular diagnostic. Compare both models at the
    % identical flat Keplerian state, with membrane AND vane SRP turned off.

    %% Gravity-only transport diagnostic
    refNoLight = ref;
    refNoLight.S_0 = 0;
    xFree = makeState(R0, OmK, zeros(ne, 1));
    xdFree = reference_EoM_optical(0, xFree, zero, zero, K, M, D, n, mesh, refNoLight, muS, ...
        zeros(3, 1), mask, []);
    xdCorrected = local_transport(xFree, xdFree, transportMap, "corrected");
    rFree = local_elastic_res(xdFree, ctx);
    rCorrected = local_elastic_res(xdCorrected, ctx);
    transport = cross(xFree(N + 4:N + 6), xFree(N + 1:N + 3));
    rTransport = KD \ (M(7:end, 1:3) * transport);
    % Independent check using the original mass and correction load.
    actualDelta = M * (xdFree(N + 1:end) - xdCorrected(N + 1:end));
    expectedDelta = [zeros(6, 1); M(7:end, 1:3)*transport];
    loadClosure = norm(actualDelta - expectedDelta, inf);
    out.freeFallDiagnostic = struct('elasticAccelInf', norm(xdFree(N + 7:end), inf), ...
        'elasticCorrectionInf', norm(rFree, inf), 'transportCorrectionInf', norm(rTransport, inf), ...
        'differenceInf', norm(rFree - rTransport, inf), 'elasticCorrection', rFree, ...
        'transportCorrection', rTransport, ...
        'correctedElasticAccelInf', norm(xdCorrected(N + 7:end), inf), ...
        'correctedElasticCorrectionInf', norm(rCorrected, inf), ...
        'correctedElasticCorrection', rCorrected, 'loadClosureInf', loadClosure);
    fprintf('\nGravity-only circular diagnostic (same state, legacy vs corrected):\n');
    fprintf('  legacy:    elastic acceleration %.6g; stiffness correction %.6g\n', ...
        out.freeFallDiagnostic.elasticAccelInf, out.freeFallDiagnostic.elasticCorrectionInf);
    fprintf('  corrected: elastic acceleration %.6g; stiffness correction %.6g\n', ...
        out.freeFallDiagnostic.correctedElasticAccelInf, ...
        out.freeFallDiagnostic.correctedElasticCorrectionInf);
    fprintf('  missing-term match %.3g; generalized-load closure %.3g\n', ...
        out.freeFallDiagnostic.differenceInf, loadClosure);
    assert(loadClosure < 1e-10 * (1 + norm(expectedDelta, inf)), ...
        'Transport generalized-load identity failed.');
    % These are numerical consistency thresholds, not a certified tidal model.
    assert(out.freeFallDiagnostic.correctedElasticAccelInf < 1e-8 && ...
        out.freeFallDiagnostic.correctedElasticCorrectionInf < 1e-8, ...
        'Corrected free-fall diagnostic failed; do not interpret corrected equilibria.');
    save(checkpoint, 'out');
    % First solve and save the mirror baseline of each scenario. No large fit loaded.

    %% Reflective reference equilibria
    base = cell(numel(scenarios), 1);
    for k = 1:numel(scenarios)
        sc = scenarios(k);
        if sc == "1AU"
            mu = muS;
            src = zeros(3, 1);
            state = @(z)makeState(R0, OmK * z(1), z(2:end));
            z0 = [1; zeros(ne, 1)];
        else
            mu = [muS, muE];
            src = [zeros(3, 1), [0; 0; R0*1e-3]];
            % Match Travis's angular-rate convention (solar GM only).
            state = @(z)makeState(R0 * z(1), OmK, z(2:end));
            z0 = [.9234; zeros(ne, 1)];
        end
        f = @(x)EOM(x, mu, src, []);
        [z, r, flag] = fsolve(@(z)local_mirror_res(f(state(z)), ctx), z0, opts);
        assert(flag > 0 && norm(r, inf) < 1e-7, 'Mirror %s solve failed: flag %d, residual %.3g.', ...
            sc, flag, norm(r, inf));
        x = state(z);
        xd = f(x);
        assert(norm(xd(1:3), inf) < 1e-7 && norm(xd(7:N), inf) < 1e-12 && ...
            norm(xd(N + 1:N + 3), inf) < 1e-8 && norm(xd(N + 4:N + 6), inf) < 1e-10, ...
            'Mirror omitted rigid residuals too large (%s).', sc);
        % Exact comparison with native reference implementation for this state.
        native = reference_EoM(0, x, zero, zero, K, M, D, n, mesh, ref, mu, src, mask);
        raw = rawEOM(x, mu, src, []);
        assert(norm(native - raw, inf) < 1e-10, 'Native/reference adapter mismatch.');
        assert(norm(local_transport(x, native, transportMap, transportMode) - xd, inf) < 1e-10, ...
            'Selected transport model mismatch.');
        assert(norm(EOM(x, mu, src, mirror) - xd, inf) < 1e-9, 'Mirror optical adapter mismatch.');
        base{k} = struct('x', x, 'mu', mu, 'src', src, 'scenario', sc);
        rr = local_record(sc, "Reflective", x, xd, mirror, ctx, flag, 0, "");
        if isempty(out.results)
            out.results = rr;
        else
            out.results(end + 1, 1) = rr;
        end  
        local_print(rr);
        save(checkpoint, 'out');
    end
    % One full fit in memory at a time, including across scenarios.

    %% Diffractive elastic equilibria by load continuation
    for j = 1:numel(fitFiles)
        opt = initialize_diffractive_srp(mesh, ref, fitFiles(j), 'Mode', 'hermite');
        assert(isfield(opt.fit, 'normalization') && strcmp(opt.fit.normalization, 'c*F/(S*A)'), ...
            'Unexpected normalization.');
        [~, id] = fileparts(fitFiles(j));
        id = string(id);
        for k = 1:numel(base)
            b = base{k};
            x0 = b.x;
            rho = x0(1:3);
            fM = @(x)EOM(x, b.mu, b.src, mirror);
            fD = @(x)EOM(x, b.mu, b.src, opt);
            state = @(q)[x0(1:6); q(:); x0(N+1:end)];
            % Flat integrated force check (point-source parallax O(L/AU)).
            flat = compute_diffractive_srp(rho, zeros(numel(eMask), 1), opt);
            e0 = eval_diffractive_hermite(opt.fit, 0, 0);
            Fscale = ref.S_0 / opt.c * ref.L ^ 2 * (R0 / norm(rho)) ^ 2;
            assert(norm(flat - Fscale * e0, inf) < 1e-7 * Fscale, 'Flat force/frame regression failed.');
            % Homotopy of optical loads in the unchanged mass/structural model.
            % Both acceleration fields evaluated at identical states, so blending
            % them is exactly equivalent to blending membrane optical loads.
            q = x0(7:N);
            a = 0;
            step = .25;
            count = 0;
            flag = 0;
            while a < 1
                at = min(1, a + step);
                accel = @(q)local_blend(fM, fD, state(q), at);
                [qt, ok, flag, dc, da] = local_solve_elastic(accel, q, ctx);
                count = count + 1;
                fprintf('  %s / %s alpha %.5f: correction %.3g, accel %.3g, accepted %d\n', ...
                    id, b.scenario, at, dc, da, ok);
                if ok
                    q = qt;
                    a = at;
                    step = min(.5, step * 1.5);
                else
                    step = step / 2;
                    assert(step >= 1 / 256, ...
                        'Continuation failed for %s / %s at %.5f (flag %d, correction %.3g, accel %.3g).', id, b.scenario, at, flag, dc, da);
                end
                clear accel
            end
            x = state(q);
            xd = fD(x);
            rr = local_record(b.scenario, id, x, xd, opt, ctx, flag, count, fitFiles(j));
            assert(rr.elasticCorrectionInf < 1e-7 && rr.elasticAccelInf < 1e-8, ...
                'Elastic acceleration balance failed for %s / %s (correction %.3g, accel %.3g).', ...
                id, b.scenario, rr.elasticCorrectionInf, rr.elasticAccelInf);
            % Confirm exact optical force insertion at solved deformation.
            [Fd, Md, Qd] = compute_diffractive_srp(rho, rr.q_full, opt);
            [Fm, Mm, Qm] = compute_diffractive_srp(rho, rr.q_full, mirror);
            delta = M \ [Fd-Fm; Md-Mm; Qd(eMask)-Qm(eMask)];
            chk = fM(x);
            assert(norm(xd(N + 1:end) - chk(N + 1:end) - delta, inf) < 1e-10 + 1e-8 * ...
                norm(delta, inf), 'Optical load insertion failed.');
            if isempty(out.results)
                out.results = rr;
            else
                out.results(end + 1, 1) = rr;
            end  
            local_print(rr);
            % Exact optical-load difference decomposition for identical rigid
            % kinematics and qdot=0. Compare grating at its converged shape
            % against mirror at its own converged shape, not at the same q.
            qMirror = zeros(numel(eMask), 1);
            qMirror(eMask) = x0(7:N);
            [Fb, Mb, Qb] = compute_diffractive_srp(rho, qMirror, mirror);
            dG = [Fd-Fb; Md-Mb];
            dDirect = KD \ (Qd(eMask) - Qb(eMask));
            dCoupling = -(KD \ (M(7:end, 1:6) * (M(1:6, 1:6) \ dG)));
            dq = q - x0(7:N);
            closure = norm(dq - dDirect - dCoupling, inf);
            fprintf('  optical shape difference: direct %.3g, rigid coupling %.3g, closure %.3g (mixed DOFs)\n', ...
                norm(dDirect, inf), norm(dCoupling, inf), closure);
            % Separate diagnostic struct array so existing result schema is unchanged.
            entry = struct('scenario', b.scenario, 'caseID', id, 'direct', dDirect, ...
                'rigidCoupling', dCoupling, 'actual', dq, 'closureInf', closure);
            if ~isfield(out, 'shapeDecomposition')
                out.shapeDecomposition = entry;
            else
                out.shapeDecomposition(end + 1, 1) = entry;
            end
            save(checkpoint, 'out');
        end
        clear fD fM opt
    end

    %% Export physical quantities and plots
    for k = 1:numel(out.results)
        rr = out.results(k);
        F = rr.F;
        torque = rr.M;
        corr = rr.deltaM;
        row = table(rr.scenario, rr.caseID, rr.radiusAU, rr.omega, rr.minW, rr.maxW, rr.rmsW, ...
            rr.cornerW(1), rr.cornerW(2), rr.cornerW(3), rr.cornerW(4), rr.edgeW(1), rr.edgeW(2), ...
            rr.edgeW(3), rr.edgeW(4), rr.maxAbsTheta, rr.flatEta(1), rr.flatEta(2), rr.flatEta(3), ...
            rr.eta(1), rr.eta(2), rr.eta(3), F(1), F(2), F(3), torque(1), torque(2), torque(3), ...
            corr(1), corr(2), corr(3), rr.rigidAccel(1), rr.rigidAccel(2), rr.rigidAccel(3), ...
            rr.angularAccel(1), rr.angularAccel(2), rr.angularAccel(3), rr.elasticAccelInf, ...
            rr.elasticCorrectionInf, rr.flag, rr.continuationSolves, 'VariableNames', ...
            {'scenario', 'caseID', 'radius_AU', 'omega_rad_s', 'minW_m', 'maxW_m', 'rmsW_m', ...
            'corner1_m', 'corner2_m', 'corner3_m', 'corner4_m', 'edge1_m', 'edge2_m', 'edge3_m', ...
            'edge4_m', 'maxAbsTheta_deg', 'flatEtaX', 'flatEtaY', 'flatEtaZ', 'etaX', 'etaY', 'etaZ', ...
            'Fx_N', 'Fy_N', 'Fz_N', 'Mx_Nm', 'My_Nm', 'Mz_Nm', 'deltaMx_Nm', 'deltaMy_Nm', ...
            'deltaMz_Nm', 'bodyVdotX_m_s2', 'bodyVdotY_m_s2', 'bodyVdotZ_m_s2', 'omegaDotX_rad_s2', ...
            'omegaDotY_rad_s2', 'omegaDotZ_rad_s2', 'elasticAccelInf_mixed', ...
            'elasticCorrectionInf_mixed', 'exitflag', 'continuationSolves'});
        out.summary = [out.summary; row];  
    end
    out.summary.maxAbsW_m = max(abs([out.summary.minW_m, out.summary.maxW_m]), [], 2);
    writetable(out.summary, fullfile(outputDir, 'elastic_equilibrium_summary.csv'));
    save(fullfile(outputDir, 'elastic_equilibrium_results.mat'), 'out');
    for k = 1:numel(scenarios)
        local_plots(out.results, scenarios(k), mesh, n, outputDir);
    end
    fprintf('\nResults: %s\n', outputDir);
    disp(out.summary(:, {'scenario', 'caseID', 'minW_m', 'maxW_m', 'maxAbsW_m', 'maxAbsTheta_deg', ...
        'etaX', 'etaZ', 'My_Nm', 'elasticCorrectionInf_mixed'}));
end

function [q, ok, flag, dc, da] = local_solve_elastic(accel, q0, c)
% Stiffness-preconditioned residual is a displacement correction, with
% derivative near -I when optical shape feedback is weak. First try cheap
% backtracked correction steps, then use a scaled central-FD fsolve if needed.
% A solver exit flag alone never establishes convergence.
    q = q0;
    flag = 0;
    [q, ok, dc, da] = local_polish(accel, q, c, 30);
    if ok
        flag = 100;
        return;
    end  % 100 = correction solver, not fsolve
    % Scaling prevents the least-squares stopping criterion from accepting
    % a physically insufficient residual near zero. Does not change roots.
    R = @(z)1e3 * local_elastic_res(accel(z), c);
    strict = optimoptions(c.opts, 'FunctionTolerance', 1e-14, 'StepTolerance', 1e-13);
    [qt, ~, flag] = fsolve(R, q, strict);
    if all(isfinite(qt))
        [qt, ok2, dc2, da2] = local_polish(accel, qt, c, 40);
        if ok2 || max(dc2 / c.corrTol, da2 / c.accelTol) < max(dc / c.corrTol, da / c.accelTol)
            q = qt;
            ok = ok2;
            dc = dc2;
            da = da2;
        end
    end
    % Independent physical checks determine acceptance; retain fsolve flag
    % for diagnosis. A zero/negative flag with both residual tests passed is OK.
end

function [q, ok, dc, da] = local_polish(accel, q, c, maxIter)
% Backtrack the stiffness correction until the two residual tests pass or no improvement occurs.
    xd = accel(q);
    r = local_elastic_res(xd, c);
    dc = norm(r, inf);
    da = norm(xd(c.N + 7:end), inf);
    merit = max(dc / c.corrTol, da / c.accelTol);
    ok = isfinite(merit) && merit < 1;
    for iter = 1:maxIter
        if ok || ~isfinite(merit)
            return;
        end
        accepted = false;
        for j = 0:10
            qt = q + 2 ^ (-j) * r;
            if ~all(isfinite(qt))
                continue;
            end
            xt = accel(qt);
            rt = local_elastic_res(xt, c);
            ct = norm(rt, inf);
            at = norm(xt(c.N + 7:end), inf);
            mt = max(ct / c.corrTol, at / c.accelTol);
            if isfinite(mt) && mt < merit
                q = qt;
                r = rt;
                dc = ct;
                da = at;
                merit = mt;
                accepted = true;
                break;
            end
        end
        ok = merit < 1;
        if ~accepted
            return;
        end
    end
end

function y = local_blend(fM, fD, x, a)
% Blend acceleration fields at the same state; equivalent to optical-load blending.
    if a == 1
        y = fD(x);
    elseif a == 0
        y = fM(x);
    else
        y = (1 - a) * fM(x) + a * fD(x);
    end
end

function r = local_elastic_res(xd, c)
% Map elastic acceleration to a stiffness-scaled displacement correction.
    r = c.KD \ (c.Se * xd(c.N + 7:end));
end

function r = local_mirror_res(xd, c)
% Combine normalized radial acceleration and the elastic correction residual.
    r = [xd(c.N+3)/c.g; local_elastic_res(xd, c)];
end

function rr = local_record(sc, id, x, xd, opt, c, flag, count, file)
% Store full elastic ordering, force/torque diagnostics and rigid/elastic accelerations.
    q = zeros(numel(c.mask), 1);
    q(c.mask) = x(7:c.N);
    rho = x(1:3);
    n = opt.n;
    nw = opt.nw;
    [F, M, Q, d] = compute_diffractive_srp(rho, q, opt);
    scale = opt.S0 / opt.c * sum(opt.A0) * (opt.rho0 / norm(rho)) ^ 2;
    Fflat = compute_diffractive_srp(rho, zeros(size(q)), opt);
    rr = struct('scenario', sc, 'caseID', id, 'file', file, 'x', x, 'xdot', xd, 'q_full', q, ...
        'radiusAU', norm(rho) / c.R0, 'omega', x(c.N + 5), 'F', F, 'M', M, 'Q', Q, 'deltaM', ...
        d.deltaM, 'eta', F / scale, 'flatEta', Fflat / scale, 'minW', min(q(1:nw)), 'maxW', ...
        max(q(1:nw)), 'rmsW', sqrt(mean(q(1:nw) .^ 2)), 'cornerW', q([1, n+1, nw-n, nw]), 'edgeW', ...
        q([n/2+1, nw-n/2, n/2*(n+1)+1, n/2*(n+1)+n+1]), 'maxAbsTheta', max(abs(d.thetaDeg)), ...
        'thetaDeg', d.thetaDeg, 'phiDeg', d.phiDeg, 'elementForce', d.Fe, 'elementW', d.wc, ...
        'rigidAccel', xd(c.N + 1:c.N + 3), 'angularAccel', xd(c.N + 4:c.N + 6), 'elasticAccelInf', ...
        norm(xd(c.N + 7:end), inf), 'elasticCorrectionInf', norm(local_elastic_res(xd, c), inf), ...
        'flag', flag, 'continuationSolves', count);
end

function local_print(r)
% Report the physical solution and convergence diagnostics.
    fprintf('\n%s | %s: R=%.9f AU; min/max w = %.7g / %.7g m\n', r.scenario, r.caseID, r.radiusAU, ...
        r.minW, r.maxW);
    fprintf('  max |w| = %.7g m; corner w = %s m\n', max(abs([r.minW, r.maxW])), ...
        mat2str(r.cornerW.', 6));
    fprintf('  eta=[% .6g % .6g % .6g], My=% .6g Nm, deltaMy=% .6g Nm\n', r.eta, r.M(2), r.deltaM(2));
    fprintf('  body vdot=%s m/s^2; omegaDot=%s rad/s^2\n', mat2str(r.rigidAccel.', 5), ...
        mat2str(r.angularAccel.', 5));
    fprintf('  elastic accel inf %.3g; scaled correction %.3g; exitflag %d\n', r.elasticAccelInf, ...
        r.elasticCorrectionInf, r.flag);
end

function local_plots(results, sc, mesh, n, dirName)
% Plot elastic shapes and boom displacement profiles for one scenario.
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
            'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');
        zticks(ax, linspace(lo, hi, 3));
        ztickformat(ax, '%.2f');
        xlabel(ax, 'x [m]', 'Color', 'k', 'FontSize', 18);
        ylabel(ax, 'y [m]', 'Color', 'k', 'FontSize', 18);
        zlabel(ax, 'w [m]', 'Color', 'k', 'FontSize', 18);
        title(ax, sprintf('%s: max |w| = %.3f m', ...
            local_label(R(j).caseID), max(abs([R(j).minW, R(j).maxW]))), ...
            'Interpreter', 'none', 'Color', 'k', 'FontSize', 20);
    end

    colormap(f, parula(256));
    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.Label.String = 'w [m]';
    cb.Label.FontSize = 20;
    cb.Label.Color = 'k';
    cb.FontSize = 18;
    cb.Color = 'k';
    title(tl, char(sc + " | Elastic shapes, vertical scale 100x"), ...
        'Color', 'k', 'FontSize', 22, 'FontWeight', 'bold');
    local_save(f, dirName, char(sc + "_elastic_shapes"));

    % Boom profiles reveal both overall compliance and optical asymmetry.
    f = figure('Color', 'w', 'Name', char(sc + " boom profiles"), 'Position', [100 100 1200 500]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for b = 1:2
        ax = nexttile(tl);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'on');
        if b == 1
            ids = 1:n + 2:nw;
        else
            ids = n + 1:n:nw - n;
        end
        s = linspace(-norm(mesh.p(:, ids(1))), norm(mesh.p(:, ids(end))), numel(ids));
        for j = 1:numel(R)
            plot(ax, s, W(ids, j), '-o', 'LineWidth', 1.6, 'MarkerSize', 4, 'DisplayName', ...
                local_label(R(j).caseID));
        end
        xlabel(ax, 'Boom coordinate [m]');
        ylabel(ax, 'w [m]');
        title(ax, sprintf('Boom %d', b));
        ylim(ax, [lo hi]);
        set(ax, 'FontSize', 15);
        if b == 1
            legend(ax, 'Location', 'best', 'Interpreter', 'none');
        end
    end
    local_save(f, dirName, char(sc + "_boom_profiles"));
end

function s = local_label(id)
% Shorten the grating identifier for display only.
    s = char(erase(erase(string(id), "HQ_"), "_Hermite"));
end

function local_save(f, dirName, name)
% Write MATLAB figure and PNG under the original output names.
    savefig(f, fullfile(dirName, [name '.fig']));
    exportgraphics(f, fullfile(dirName, [name '.png']), 'Resolution', 250);
end

function xd = local_transport(x, xd, transportMap, mode)
% Apply ONLY the translational inertial transport missing from elastic rows.
% M * delta(Vdot) = [0_(6x1); -M_er(:,1:3)*(omega x v)].
% The coupled acceleration correction must include rigid components too.
    if mode == "legacy"
        return;
    end
    N = size(transportMap, 1);
    aTransport = cross(x(N + 4:N + 6), x(N + 1:N + 3));
    xd(N + 1:end) = xd(N + 1:end) - transportMap * aTransport;
end
