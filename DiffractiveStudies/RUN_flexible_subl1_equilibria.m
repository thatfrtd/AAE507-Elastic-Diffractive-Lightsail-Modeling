function out = RUN_flexible_subl1_equilibria(fitFiles, n, settings)
% RUN_FLEXIBLE_SUBL1_EQUILIBRIA - Find artificial orbital equilibria of rigid and flexible solar sails.
% Independently searches each model at prescribed attitudes in the
% heliocentric rotating frame using bounded multistart least squares.
% The flexible model balances elastic acceleration with constant mass
% and stiffness matrices and translational inertial transport included.
% An ideal hub torque enforces rotational balance; vane trim is not solved.
%
% Inputs:
%     fitFiles - Hermite force MAT paths; empty for reflective only.
%     n        - Even mesh discretization (default: 14).
%     settings - Study preset ("pilot", "collinear", "coplanar", "near",
%                or "full") or scalar struct overriding local_config defaults.
%                thetaDeg, phiDeg and clockDeg specify angles in degrees.
%                The clock is the azimuth of total flat optical force.
%                convention selects the rotating-frame model:
%                "rigid-v1.4" uses total GM and the indirect Earth term;
%                "paper" uses solar GM without the indirect term.
%                Parallel processing defaults to two process workers;
%                forceParallel=false enables the memory guard.
%
% Output:
%     out - Accepted roots, search attempts, elastic profiles, attitude
%           matrices, rigid/flexible matches and timing information.
%
% Positions in the root tables are normalized by R0; physical distances
% and displacements use metres. Matches identify nearest positions at
% common attitudes, not proven branch correspondence. Results are saved
% in the specified tag folder. Checkpoints do not support automatic resume;
% reusing a tag can overwrite existing results.

    %% Inputs and defaults
    if nargin < 1
        fitFiles = strings(0, 1);
    end
    if nargin < 2 || isempty(n)
        n = 14;
    end
    if nargin < 3 || isempty(settings)
        settings = "pilot";
    end
    cfg = local_config(settings);
    fitFiles = string(fitFiles(:));
    runTimer = tic;
    assert(all(isfile(fitFiles)), 'A surrogate path is missing.');
    fitIDs = strings(numel(fitFiles), 1);
    for fitIndex = 1:numel(fitFiles)
        [~, fitIDs(fitIndex)] = fileparts(fitFiles(fitIndex));
    end
    assert(numel(unique(["Reflective"; string(fitIDs(:))])) == numel(fitFiles) + 1, ...
        'Surrogate basenames must be distinct and must not be Reflective.');
    validateattributes(n, {'numeric'}, {'real', 'finite', 'scalar', 'integer'});
    assert(isscalar(n) && n >= 2 && n == fix(n) && mod(n, 2) == 0, 'n must be even.');

    %% Reference structure and rotating-frame constants
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(root));
    assert(isfile(fullfile(root, 'reference_prob_data.mat')), ...
        'reference_prob_data.mat not found in the repository root.');
    S = load(fullfile(root, 'reference_prob_data.mat'), 'ref');
    ref = S.ref;
    mesh = construct_mesh(n, ref.L);
    [K, ~] = assemble_stiffness_matrix(n, mesh, ref);
    [M, ~] = assemble_mass_matrix(n, mesh, ref, 'consistent');
    nw = (n + 1) ^ 2;
    mask = true(size(M, 1), 1);
    mask(6 + [n^2/2+n+1, nw+n/2+1, nw+n+n/2+2]) = false;
    M = M(mask, mask);
    K = K(mask, mask);
    D = assemble_damping_matrix(K, M, ref.zeta);
    % Collect constant mechanics, physical scales and solver settings.
    c = struct('ref', ref, 'mesh', mesh, 'n', n, 'nw', nw, 'M', M, 'K', K, 'D', D, 'eMask', ...
        mask(7:end), 'R0', ref.r_0, 'muS', 132712440017.99, 'muE', 398600.4415, 'cfg', cfg);
    c.ne = size(M, 1) - 6;
    c.Mev = M(7:end, 1:3);
    c.root = root;
    c.mass = trace(M(1:3, 1:3)) / 3;
    c.Omega = sqrt(c.muS / (c.R0 * 1e-3) ^ 3);
    c.indirect = 0;
    if cfg.convention == "rigid-v1.4"
        c.Omega = sqrt((c.muS + c.muE) / (c.R0 * 1e-3) ^ 3);
        c.indirect = 1;
    end
    c.g = c.Omega ^ 2 * c.R0;
    c.kappa = ref.S_0 * ref.L ^ 2 / (299792458 * c.mass * c.g);
    c.zero = zeros(c.ne, 1);
    [c.rcu, c.nvc] = control_vane_centers_normals(ref.uc_alpha, zeros(4, 1), zeros(4, 1), ref.l, ...
        ref.r_c);
    assert(norm(c.nvc - repmat([0; 0; 1], 1, 4), 'fro') < 1e-10, ...
        'Zero vane articulation is not coaligned. Review clock convention.');
    c.mm = ref.sigma_m * ref.t_m * (ref.L / n) ^ 2 / 2;
    c.mb = ref.sigma_b * ref.L_b / n * pi * (ref.r_b ^ 2 - (ref.r_b - ref.t_b) ^ 2);
    c = local_factor(c);
    % Safety guard: the driver uses the explicit v1.3 load balance, not a
    % modified general_EoM. No double insertion of the transport term.
    assert(norm(K(1:6, :), inf) < 1e-12 && norm(D(1:6, :), inf) < 1e-12, ...
        'Expected free rigid coordinates.');
    assert(norm(M(1:3, 1:3) - c.mass * eye(3), 'fro') < 1e-10 * c.mass, ...
        'Unexpected translation mass block.');

    %% Output and worker setup
    outputDir = fullfile(root, 'FlexibleSubl1Results', char(cfg.convention), char(cfg.tag), ...
        sprintf('n%d', n));
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    fprintf('\n=== Flexible sub-L1 rediscovery v1.1.3 | n=%d | %s ===\n', n, cfg.convention);
    fprintf('Independent multistart; no homotopy. Fixed attitude; ideal hub trim torque.\n');
    fprintf('Output: %s\n', outputDir);
    [~, workerCount] = local_pool(cfg, fitFiles);
    local_memory_report(fitFiles);
    fprintf('Spatial/collinear jobs: %d parallel workers (0 = serial).\n', workerCount);

    %% Physical and numerical preflight checks
    mirror = initialize_diffractive_srp(mesh, ref, [], 'Mode', 'reflective');
    % Test both the zero-transverse and mixed-angle paths before solving.
    local_basis_preflight(mirror, c, "Reflective");
    % Regression at the corrected reflective radial root. This must reproduce
    % v1.3 when the paper convention is selected; both conventions must satisfy
    % the full translational/elastic residuals.
    A0 = local_attitude([.9232; 0; 0], [0; 0; 1], [1; 0; 0], 0);
    [st, ok] = local_evaluate([.9232; 0; 0], A0, c, mirror, true, true);
    assert(ok && st.elasticCorrectionInf < cfg.elasticTol, 'Reflective elastic preflight failed.');
    fprintf('Reflective preflight: correction %.3e, load closure %.3e\n', st.elasticCorrectionInf, ...
        st.loadClosure);
    % Check rigid optical/gravity reduction against the rigid point model
    % at a generic tilted, off-axis location (finite-size differences allowed).
    rTest = [.94; .006; -.008];
    [kg, tg, er, et] = local_flat_basis(23, 0, mirror, c);
    At = local_attitude(rTest, kg, tg, 37);
    [stR, okR] = local_evaluate(rTest, At, c, mirror, false, true);
    [~, Et] = local_attitude(rTest, kg, tg, 37);
    d = rTest - [1; 0; 0];
    aS = c.muS * 1e9 / (c.Omega ^ 2 * c.R0 ^ 3);
    aE = c.muE * 1e9 / (c.Omega ^ 2 * c.R0 ^ 3);
    expected = [rTest(1:2); 0] - aS * rTest / norm(rTest) ^ 3 - aE * d / norm(d) ^ 3 - c.indirect * ...
        aE * [1; 0; 0] ...
        +c.kappa * (er * Et(:, 1) + et * (cosd(37) * Et(:, 2) + sind(37) * Et(:, 3))) / norm(rTest) ^ 2;
    assert(okR && norm(At * stR.vdot / c.g - expected, inf) < 1e-7, ...
        'Rigid point-model regression failed.');
    % Free-fall check with uniform gravity only, no SRP. At zero elastic velocity,
    % the corrected transport term cancels the translational inertial load.
    rho = A0.' * [.9232*c.R0; 0; 0];
    om = A0.' * [0; 0; c.Omega];
    v = cross(om, rho);
    V = [v; om; c.zero];
    p = M * V;
    a = cross(om, v);
    gtest = [M(:, 1:3)*a];
    inert = [cross(om, p(1:3)); cross(v, p(1:3))+cross(om, p(4:6)); c.Mev*a];
    rr = gtest - inert - D * V;
    freeRes = rr(7:end) - c.Mev * (c.Mv \ rr(1:3));
    assert(norm(c.KD \ freeRes, inf) < 1e-8, 'Uniform gravity preflight failed.');

    %% Initialize result containers
    out = struct('version', '1.1.3', 'settings', cfg, 'n', n, 'fitFiles', fitFiles, 'mesh', mesh, ...
        'roots', table(), 'attempts', table(), 'profiles', {{}}, 'attitudes', {{}}, 'collinear', ...
        table(), 'collinearAttempts', table(), 'collinearProfiles', {{}});
    out.Omega = c.Omega;
    out.mass = c.mass;
    out.R0 = c.R0;
    out.indirect = c.indirect;
    out.outputDir = outputDir;
    out.workerCount = workerCount;
    out.caseTiming = table();
    out.pilotAudit = table();
    out.pilotAuditPass = NaN;  % NaN = not performed
    [gitStatus, sha] = system(sprintf('git -C "%s" rev-parse HEAD', root));
    if gitStatus == 0
        out.gitCommit = strtrim(sha);
    end

    %% Independent membrane searches
    files = [""; fitFiles];
    for j = 1:numel(files)
        caseTimer = tic;
        if j == 1
            optical = mirror;
            id = "Reflective";
        else
            optical = initialize_diffractive_srp(mesh, ref, files(j), 'Mode', 'hermite');
            [~, id] = fileparts(files(j));
            id = string(id);
            local_basis_preflight(optical, c, id);
        end
        % Lazy factory loads/factorizes ONCE per worker per grating; do not
        % repeatedly transmit multi-GB fit arrays or decomposition objects.
        WC = [];
        if workerCount > 0
            raw = rmfield(c, {'KD', 'Mv', 'Se', 'opt', 'Kee'});
            file = files(j);
            WC = parallel.pool.Constant(@()local_worker(raw, file));
            cleanupWC = onCleanup(@()delete(WC));
        end
        if cfg.collinear
            [Rcol, Acol, Wcol] = local_collinear(c, optical, id, WC, workerCount);
            out.collinear = [out.collinear; Rcol];
            out.collinearAttempts = [out.collinearAttempts; Acol];
            out.collinearProfiles = [out.collinearProfiles; Wcol];
            save(fullfile(outputDir, 'partial.mat'), 'out');
            if ~isempty(out.collinear)
                writetable(out.collinear, fullfile(outputDir, 'collinear_roots_partial.csv'));
            end
            writetable(out.collinearAttempts, fullfile(outputDir, 'collinear_attempts_partial.csv'));
        end
        if ~isempty(cfg.clockDeg)
            angles = local_angles(cfg, optical, j == 1);
            clocks = cfg.clockDeg(:).';
            % Prepare each angular response and radial seed once; the same
            % immutable job description is used by the two independent models.
            J = local_jobs(angles, clocks, optical, c);
            nj = numel(J);
            fprintf('\n%s: %d independent attitude/clock jobs\n', id, nj);
            % Batches preserve checkpoints; parfor result order is deterministic.
            for first = 1:cfg.batchSize:nj
                last = min(nj, first + cfg.batchSize - 1);
                jobs = J(first:last);
                njb = numel(jobs);
                % One cell per job: roots, attempts, profiles and attitudes.
                % Concatenation below preserves the order of the original search.
                RR = cell(njb, 1);
                AT = RR;
                WW = RR;
                AA = RR;
                if workerCount > 0
                    parfor (i = 1:njb, workerCount)
                        w = WC.Value;
                        [RR{i}, AT{i}, WW{i}, AA{i}] = local_spatial_job(jobs(i), w.c, w.optical, id);
                    end
                else
                    for i = 1:njb
                        [RR{i}, AT{i}, WW{i}, AA{i}] = local_spatial_job(jobs(i), c, optical, id);
                    end
                end
                out.roots = [out.roots; vertcat(RR{:})];
                out.attempts = [out.attempts; vertcat(AT{:})];
                out.profiles = [out.profiles; vertcat(WW{:})];
                out.attitudes = [out.attitudes; vertcat(AA{:})];
                fprintf('  %d/%d jobs; %d total roots; %d attempts | %.1f s (case)\n', last, nj, ...
                    height(out.roots), height(out.attempts), toc(caseTimer));
                save(fullfile(outputDir, 'partial.mat'), 'out');
            end
        end
        if workerCount > 0
            clear cleanupWC WC;
        end
        clear optical
        elapsed = toc(caseTimer);
        out.caseTiming = [out.caseTiming; table(id, elapsed, 'VariableNames', ...
            {'caseID', 'wallSeconds'})];
        save(fullfile(outputDir, 'partial.mat'), 'out');
        if ~isempty(out.roots)
            writetable(out.roots, fullfile(outputDir, 'equilibrium_roots_partial.csv'));
        end
        if ~isempty(out.attempts)
            writetable(out.attempts, fullfile(outputDir, 'search_attempts_partial.csv'));
        end
    end

    %% Finalize, validate and export results
    out.wallSeconds = toc(runTimer);
    writetable(out.caseTiming, fullfile(outputDir, 'case_timing.csv'));
    if isempty(out.roots)
        assert(~isempty(out.collinear), 'No accepted roots; inspect partial.mat.');
        out.matches = table();
        T = out.collinear;
        a = T.caseID == "Reflective" & T.model == "Flexible" & abs(T.theta_deg) < 1e-4;
        assert(any(a), 'Reflective normal collinear anchor not found.');
        if cfg.convention == "paper" && n == 14
            assert(any(abs(T.R_over_R0(a) - .923188504) < 2e-7 & abs(T.maxAbsW_m(a) - ...
                .1694856) < 2e-5), 'v1.3 paper-convention anchor failed.');
        end
        writetable(out.collinear, fullfile(outputDir, 'collinear_roots.csv'));
        writetable(out.collinearAttempts, fullfile(outputDir, 'collinear_attempts.csv'));
        save(fullfile(outputDir, 'equilibrium_results.mat'), 'out');
        if cfg.makePlots
            local_col_plot(out.collinear, outputDir);
        end
        fprintf('Saved %d independent collinear roots.\n', height(out.collinear));
        return
    end
    out.matches = local_match(out.roots, cfg.rootTol);
    % Automatic regression against the untouched v1.0 pilot, when available.
    if cfg.tag == "pilot_v1_1_3"
        oldFile = fullfile(root, 'FlexibleSubl1Results', char(cfg.convention), 'pilot', ...
            sprintf('n%d', n), 'equilibrium_results.mat');
        if isfile(oldFile)
            old = load(oldFile, 'out');
            [out.pilotAudit, out.pilotAuditPass] = local_pilot_audit(old.out, out);
            writetable(out.pilotAudit, fullfile(outputDir, 'pilot_regression.csv'));
            if ~out.pilotAuditPass
                warning('Pilot regression did not recover all baseline roots within tolerances. Inspect pilot_regression.csv before dense search.');
            end
        else
            fprintf('No v1.0 pilot MAT found; automatic regression skipped.\n');
        end
    end
    % Reflective normal-incidence anchor with same orientation as v1.3.
    T = out.roots;
    idx = T.caseID == "Reflective" & T.model == "Flexible" & T.theta_deg == 0 & abs(T.y) < 1e-7 & abs(T.z) < 1e-7;
    if any(idx)
        [~, ii] = min(abs(T.x(idx) - .923188504));
        a = find(idx);
        a = a(ii);
        fprintf('Reflective radial anchor: R/R0=%.9f, max |w|=%.8f m\n', T.R_over_R0(a), T.maxAbsW_m(a));
        if cfg.convention == "paper" && n == 14
            assert(abs(T.R_over_R0(a) - .923188504) < 2e-7 && abs(T.maxAbsW_m(a) - .1694856) < 2e-5, ...
                'v1.3 paper-convention anchor failed.');
        end
    else
        warning('Reflective radial anchor not found.');
    end
    if cfg.collinear
        if ~isempty(out.collinear)
            writetable(out.collinear, fullfile(outputDir, 'collinear_roots.csv'));
        end
        writetable(out.collinearAttempts, fullfile(outputDir, 'collinear_attempts.csv'));
    end
    writetable(out.roots, fullfile(outputDir, 'equilibrium_roots.csv'));
    writetable(out.attempts, fullfile(outputDir, 'search_attempts.csv'));
    writetable(out.matches, fullfile(outputDir, 'rigid_flexible_matches.csv'));
    save(fullfile(outputDir, 'equilibrium_results.mat'), 'out');
    if cfg.makePlots
        if exist('PLOT_flexible_subl1_equilibria', 'file') == 2 && ...
            all(ismember(["Reflective", "NNA_HQ_Hermite", "HQ_G_m30_m1", "HQ_G_global"], ...
            unique(out.roots.caseID)))
            PLOT_flexible_subl1_equilibria(fullfile(outputDir, 'equilibrium_results.mat'));
        else
            local_plots(out, outputDir);
        end
        if ~isempty(out.collinear)
            local_col_plot(out.collinear, outputDir);
        end
    end
    disp(groupsummary(out.roots, {'caseID', 'model'}));
    fprintf('\nSaved %d roots from %d attempts to %s\n', height(out.roots), height(out.attempts), ...
        outputDir);
    fprintf('Solver wall time (including setup, excluding final plotting): %.1f s\n', out.wallSeconds);
end

function c = local_factor(c)
% Factor constant reduced matrices once; reuse the solves in every trial.
    % Kee: elastic stiffness; KD: its factorization. Mv: translation mass.
    % Se: translation-eliminated elastic mass (angular acceleration fixed).
    c.Kee = c.K(7:end, 7:end);
    c.KD = decomposition(c.Kee);
    c.Mv = decomposition(c.M(1:3, 1:3));
    c.Se = decomposition(c.M(7:end, 7:end) - c.Mev * (c.Mv \ c.M(1:3, 7:end)));
    c.opt = optimoptions('lsqnonlin', 'Display', 'off', 'FunctionTolerance', 1e-14, 'StepTolerance', ...
        1e-12, 'OptimalityTolerance', 1e-12, 'MaxIterations', 80, 'MaxFunctionEvaluations', 400, ...
        'FiniteDifferenceStepSize', 1e-6, 'UseParallel', false);
end

function w = local_worker(raw, file)
% Load one optical model and factor the mechanics on a process worker.
    addpath(genpath(raw.root));
    w.c = local_factor(raw);
    if strlength(file) == 0
        w.optical = initialize_diffractive_srp(raw.mesh, raw.ref, [], 'Mode', 'reflective');
    else
        w.optical = initialize_diffractive_srp(raw.mesh, raw.ref, file, 'Mode', 'hermite');
    end
end

function [p, nw] = local_pool(cfg, files)
% Process workers are used for compatibility with Optimization Toolbox and
% existing functions. Keep memory use conservative: each holds one fit.
    p = [];
    nw = 0;
    if ~cfg.parallel
        return;
    end
    if ~license('test', 'Distrib_Computing_Toolbox') || exist('parpool', 'file') ~= 2
        if cfg.forceParallel
            error('Forced parallel execution requires Parallel Computing Toolbox.');
        end
        fprintf('Parallel Computing Toolbox unavailable: using serial jobs.\n');
        return;
    end
    want = cfg.workers;
    if want == 0
        want = 2;
    end
    if cfg.forceParallel
        assert(want >= 2, 'Forced parallel execution requires at least two workers.');
        fprintf('Forced parallel: requesting %d process workers; RAM guard bypassed. Paging may occur.\n', want);
    end
    % On Windows, estimate available RAM; reserve a client fit and 2 GiB.
    % This is a heuristic, not a promise of exact peak memory consumption.
    if ispc && ~cfg.forceParallel
        try
            bytes = 0;
            for k = 1:numel(files)
                d = dir(files(k));
                estimate = 2 * d.bytes;
                try
                    info = whos('-file', char(files(k)), 'fit');
                    if ~isempty(info) && info.bytes > 0
                        estimate = 1.25 * max(info.bytes, d.bytes);
                    end
                catch
                    % Use conservative disk-size estimate when metadata unavailable.
                end
                bytes = max(bytes, estimate);
            end
            [~, m] = memory;
            avail = m.PhysicalMemory.Available;
            perWorker = max(1.0 * 2 ^ 30, bytes + 0.75 * 2 ^ 30);
            cap = max(0, floor((avail - 2 * 2 ^ 30 - bytes) / perWorker));
            want = min(want, cap);
        catch
            fprintf('RAM query unavailable: using serial jobs.\n');
            return;
        end
    end
    if want < 2
        fprintf('RAM guard: using serial jobs (no extra fit copies).\n');
        return;
    end
    try
        p = gcp('nocreate');
        if isempty(p)
            cl = parcluster('local');
            want = min(want, cl.NumWorkers);
            if want < 2
                if cfg.forceParallel
                    error('Local cluster permits fewer than two workers.');
                end
                return;
            end
            p = parpool(cl, want);
        elseif isa(p, 'parallel.ThreadPool')
            if cfg.forceParallel
                error('Close the existing thread pool with delete(gcp(''nocreate'')) and rerun.');
            end
            fprintf('Existing thread pool not used: process pool required for compatibility. Using serial.\n');
            return;
        end
        % A Constant can be initialized on different workers across batches.
        % Do not allow a pre-existing oversized pool to accumulate extra fits.
        if p.NumWorkers > want
            if cfg.forceParallel
                error('Existing pool has %d workers, requested %d. Close it with delete(gcp(''nocreate'')) and rerun.', p.NumWorkers, want);
            end
            fprintf('Existing pool has %d workers; RAM/requested cap is %d. Using serial; close pool to resize.\n', p.NumWorkers, want);
            return;
        end
        nw = p.NumWorkers;
        if nw < 2
            if cfg.forceParallel
                error('Existing pool has fewer than two workers. Close it and rerun.');
            end
            nw = 0;
        end
    catch ME
        if cfg.forceParallel
            rethrow(ME);
        end
        warning('Parallel pool unavailable (%s); using serial jobs.', ME.message);
        p = [];
        nw = 0;
    end
end

function J = local_jobs(angles, clocks, opt, c)
% Create deterministic incidence/clock jobs and their geometric multistart seeds.
    nj = size(angles, 1) * numel(clocks);
    J = repmat(struct('th', 0, 'ph', 0, 'clock', 0, 'kg', zeros(3, 1), 'tg', zeros(3, 1), 'seeds', ...
        zeros(3, 0)), nj, 1);
    [KG, TG, ER, ET] = local_flat_basis(angles(:, 1).', angles(:, 2).', opt, c);
    i = 0;
    for a = 1:size(angles, 1)
        th = angles(a, 1);
        ph = angles(a, 2);
        kg = KG(:, a);
        tg = TG(:, a);
        et = ET(a);
        radial = local_radial_seed(ER(a), c);
        for k = 1:numel(clocks)
            clock = clocks(k);
            seeds = local_seeds(radial, et, clock, c.cfg);
            if c.cfg.coplanar
                seeds(3, :) = 0;
                seeds = unique(seeds.', 'rows', 'stable').';
            end
            i = i + 1;
            J(i) = struct('th', th, 'ph', ph, 'clock', clock, 'kg', kg, 'tg', tg, 'seeds', seeds);
        end
    end
end

function [R, attempts, W, AA] = local_spatial_job(J, c, optical, id)
% Solve each seed for both models independently; retain all attempt diagnostics.
    R = table();
    attempts = table();
    W = cell(0, 1);
    AA = cell(0, 1);
    cfg = c.cfg;
    nw = c.nw;
    th = J.th;
    ph = J.ph;
    clock = J.clock;
    kg = J.kg;
    tg = J.tg;
    seeds = J.seeds;
    for flex = [false true]
        label = "Rigid";
        if flex
            label = "Flexible";
        end
        found = zeros(3, 0);
        for s = 1:size(seeds, 2)
            seed = seeds(:, s);
            [r, flag, info, st, valid, A] = local_spatial_solve(seed, kg, tg, clock, c, optical, flex);
            % Rejected trials carry infinite residuals until a valid state exists.
            orbital = Inf;
            ec = Inf;
            ea = Inf;
            if valid
                orbital = norm(st.vdot / c.g, inf);
                if cfg.coplanar
                    orbital = max(orbital, norm(A * st.vdot / c.g, inf));
                end
                ec = st.elasticCorrectionInf;
                ea = st.elasticAccelInf;
            end
            inside = r(1) > 0 && r(1) < 1 && norm(r) < 1 && norm(r - [1; 0; 0]) > cfg.minEarthDistance;
            accepted = valid && inside && orbital < cfg.orbitTol && ec < cfg.elasticTol && ...
                ea < cfg.accelTol;
            duplicate = accepted && any(vecnorm(found - r, 2, 1) < cfg.rootTol);
            status = "failed";
            if ~valid
                status = "invalid-optics-or-elastic";
            elseif ~inside
                status = "outside-domain";
            elseif accepted
                status = "accepted";
            end
            if duplicate
                status = "duplicate";
            end
            % Record the attempt even if it fails or duplicates a root.
            ar = table(id, label, th, ph, clock, s, seed(1), seed(2), seed(3), r(1), r(2), r(3), ...
                orbital, ec, ea, flag, info.funcCount, status, 'VariableNames', ...
                {'caseID', 'model', 'theta_deg', 'phi_deg', 'clock_deg', 'seedID', 'seedX', 'seedY', ...
                'seedZ', 'x', 'y', 'z', 'orbitalResidual_nd', 'elasticCorrectionInf', ...
                'elasticAccelInf', 'exitflag', 'evaluations', 'status'});
            attempts = [attempts; ar];  %#ok<AGROW>
            if ~accepted || duplicate
                continue;
            end
            found(:, end + 1) = r;  %#ok<AGROW>
            q = st.qfull(1:nw);
            F = st.Fmem;
            torque = st.Mmem;
            gm = torque + st.deltaM;
            % Store the accepted physical state using the established CSV schema.
            row = table(id, label, th, ph, clock, size(found, 2), r(1), r(2), r(3), norm(r), ...
                norm(r - [1; 0; 0]), min(q), max(q), max(abs(q)), sqrt(mean(q .^ 2)), st.maxTheta, ...
                F(1), F(2), F(3), st.etaSun(1), st.etaSun(2), st.etaSun(3), torque(1), torque(2), ...
                torque(3), gm(1), gm(2), gm(3), st.trim(1), st.trim(2), st.trim(3), norm(st.trim), ...
                orbital, ec, ea, flag, 'VariableNames', {'caseID', 'model', 'theta_deg', 'phi_deg', ...
                'clock_deg', 'rootID', 'x', 'y', 'z', 'R_over_R0', 'earthDistance_over_R0', 'minW_m', ...
                'maxW_m', 'maxAbsW_m', 'rmsW_m', 'maxAbsTheta_deg', 'Fx_body_N', 'Fy_body_N', ...
                'Fz_body_N', 'etaRadial', 'etaTangential', 'etaCross', 'Mx_mem_Nm', 'My_mem_Nm', ...
                'Mz_mem_Nm', 'Mx_geom_Nm', 'My_geom_Nm', 'Mz_geom_Nm', 'trimX_Nm', 'trimY_Nm', ...
                'trimZ_Nm', 'trimNorm_Nm', 'orbitalResidual_nd', 'elasticCorrectionInf', ...
                'elasticAccelInf', 'exitflag'});
            R = [R; row];  %#ok<AGROW>
            W{end+1, 1} = st.qfull;
            AA{end+1, 1} = A;
        end
    end
end

function [r, flag, info, st, ok, A] = local_spatial_solve(seed, kg, tg, clock, c, opt, flex)
% Frozen predictor obtained independently at this seed; use inverse-square
% scaling as an initial guess ONLY. No stateful objective or branch reuse.
% The exact elastic residual is solved at every trial; cold fallback if
% the predictor is outside the optical chart or fails to converge.
    q0 = [];
    Rseed = norm(seed);
    if flex && c.cfg.predictor
        A0 = local_attitude(seed, kg, tg, clock);
        [s, ok] = local_evaluate(seed, A0, c, opt, true, false);
        if ok
            q0 = s.q;
        end
    end
    if c.cfg.coplanar
        ix = 1:2;
    else
        ix = 1:3;
    end
    fun = @(z)local_seed_objective(z, kg, tg, clock, c, opt, flex, q0, Rseed);
    [z, ~, ~, flag, info] = lsqnonlin(fun, seed(ix), c.cfg.lower(ix), c.cfg.upper(ix), c.opt);
    r = zeros(3, 1);
    r(ix) = z;
    % Mandatory cold re-evaluation before accepting. Return this same state
    % to the caller instead of computing a second full elastic solution.
    A = local_attitude(r, kg, tg, clock);
    [st, ok] = local_evaluate(r, A, c, opt, flex, true);
    if ~isempty(q0)
        inside = r(1) > 0 && r(1) < 1 && norm(r) < 1 && norm(r - [1; 0; 0]) > c.cfg.minEarthDistance;
        if ~ok || ~inside || norm(st.vdot / c.g, inf) >= c.cfg.orbitTol || ...
                (c.cfg.coplanar && norm(A * st.vdot / c.g, inf) >= c.cfg.orbitTol)
            oldCount = info.funcCount;
            [z, ~, ~, flag, info] = lsqnonlin(@(z)local_seed_objective(z, kg, tg, clock, c, opt, ...
                flex, [], Rseed), seed(ix), c.cfg.lower(ix), c.cfg.upper(ix), c.opt);
            info.funcCount = info.funcCount + oldCount;
            r(ix) = z;
            A = local_attitude(r, kg, tg, clock);
            [st, ok] = local_evaluate(r, A, c, opt, flex, true);
        end
    end
end

function f = local_seed_objective(z, kg, tg, clock, c, opt, flex, q0, Rseed)
% Return the dimensionless translational residual for lsqnonlin.
    r = zeros(3, 1);
    r(1:numel(z)) = z;
    A = local_attitude(r, kg, tg, clock);
    if isempty(q0)
        q = [];
    else
        q = q0 * (Rseed / norm(r)) ^ 2;
    end
    [st, ok] = local_evaluate(r, A, c, opt, flex, false, q);
    if ~ok && ~isempty(q)
        [st, ok] = local_evaluate(r, A, c, opt, flex, false);
    end
    if ok
        if c.cfg.coplanar
            f = (A * st.vdot) / c.g;
            f = f(1:2);
        else
            f = st.vdot / c.g;
        end
    else
        f = ones(numel(z), 1) * (10 + norm(r));
    end
end

function cfg = local_config(settings)
% Define study presets and validate user overrides without changing defaults.
    % All position bounds and orbital/root tolerances are nondimensional.
    % The angular grids are in degrees; elastic tolerances retain the
    % original mixed displacement/slope and acceleration conventions.
    cfg = struct('tag', "pilot_v1_1_3", 'convention', "rigid-v1.4", 'thetaDeg', ...
        [-60 -30 -10 -5 0 5 10 30 60], 'phiDeg', 0, 'clockDeg', [0 90 180 270], ...
        'lower', [.05; -.98; -.98], 'upper', [.99999; .98; .98], 'minEarthDistance', 1e-4, ...
        'orbitTol', 1e-10, 'elasticTol', 1e-8, 'accelTol', 1e-8, 'rootTol', 1e-8, 'seedMode', ...
        "standard", 'collinear', true, 'collinearThetaSeeds', unique([-80:10:80, -5 -2 -1 0 1 2 5]), ...
        'parallel', true, 'forceParallel', true, 'workers', 2, 'batchSize', 32, 'coplanar', false, ...
        'predictor', true, 'makePlots', false);
    if isstruct(settings)
        assert(isscalar(settings), 'settings must be a scalar struct.');
        fn = fieldnames(settings);
        for k = 1:numel(fn)
            assert(isfield(cfg, fn{k}), 'Unknown setting %s', fn{k});
            cfg.(fn{k}) = settings.(fn{k});
        end
    else
        switch string(settings)
            case "pilot"
            case "collinear"
                cfg.tag = "collinear_v1_1_3";
                cfg.clockDeg = [];
            case "coplanar"
                cfg.tag = "coplanar_v1_1_3";
                cfg.thetaDeg = -85:1:85;
                cfg.phiDeg = 0;
                cfg.clockDeg = [0 180];
                cfg.coplanar = true;
                cfg.collinear = false;
            case "near"
                cfg.tag = "near_v1_1_3";
                cfg.thetaDeg = -10:.5:10;
                cfg.phiDeg = -90:30:90;
                cfg.clockDeg = 0:45:315;
            case "full"
                cfg.tag = "full_v1_1_3";
                cfg.thetaDeg = unique([-88:2:88, -85:5:85, 0]);
                cfg.phiDeg = -90:5:90;
                cfg.clockDeg = unique([0:15:345, 85 89 91 95 265 269 271 275]);
            otherwise
                error('Use pilot, coplanar, collinear, near, full, or a settings struct.');
        end
    end
    cfg.tag = string(cfg.tag);
    cfg.convention = string(cfg.convention);
    cfg.seedMode = string(cfg.seedMode);
    assert(isscalar(cfg.tag) && ~ismissing(cfg.tag) && strlength(cfg.tag) > 0, ...
        'settings.tag must be a nonempty scalar string.');
    assert(isscalar(cfg.convention) && isscalar(cfg.seedMode), ...
        'convention and seedMode must be scalar strings.');
    assert(ismember(cfg.convention, ["rigid-v1.4", "paper"]), 'Invalid orbital convention.');
    assert(ismember(cfg.seedMode, ["standard", "wide"]), 'Invalid seed mode.');
    validateattributes(cfg.thetaDeg, {'numeric'}, {'real', 'finite', 'vector', 'nonempty'});
    validateattributes(cfg.phiDeg, {'numeric'}, {'real', 'finite', 'vector', 'nonempty'});
    if ~isempty(cfg.clockDeg)
        validateattributes(cfg.clockDeg, {'numeric'}, {'real', 'finite', 'vector'});
    end
    cfg.thetaDeg = cfg.thetaDeg(:).';
    cfg.phiDeg = cfg.phiDeg(:).';
    cfg.clockDeg = cfg.clockDeg(:).';
    assert(all(abs(cfg.thetaDeg) < 90) && all(abs(cfg.phiDeg) <= 90), 'Invalid angular grid.');
    for flagName = {'parallel', 'coplanar', ...
            'collinear', 'predictor', 'makePlots'}
        validateattributes(cfg.(flagName{1}), {'logical', 'numeric'}, ...
            {'scalar', 'binary'}, mfilename, flagName{1});
    end
    for toleranceName = {'orbitTol', 'elasticTol', 'accelTol', 'rootTol'}
        validateattributes(cfg.(toleranceName{1}), {'numeric'}, ...
            {'real', 'finite', 'scalar', 'positive'}, mfilename, toleranceName{1});
    end
    validateattributes(cfg.minEarthDistance, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'});
    validateattributes(cfg.lower, {'numeric'}, {'real', 'finite', 'size', [3, 1]});
    validateattributes(cfg.upper, {'numeric'}, {'real', 'finite', 'size', [3, 1]});
    assert(all(cfg.lower < cfg.upper), 'Each lower bound must be below its upper bound.');
    assert(cfg.collinear || ~isempty(cfg.clockDeg), 'Select at least one equilibrium search.');
    if cfg.collinear
        validateattributes(cfg.collinearThetaSeeds, {'numeric'}, ...
            {'real', 'finite', 'vector', 'nonempty'});
    end
    assert(~cfg.collinear || any(abs(cfg.collinearThetaSeeds) < 88), 'No valid collinear seeds.');
    validateattributes(cfg.forceParallel, {'logical', 'numeric'}, {'scalar', 'binary'});
    assert(~cfg.forceParallel || cfg.parallel, 'forceParallel requires parallel=true.');
    validateattributes(cfg.workers, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'});
    validateattributes(cfg.batchSize, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'});
    if cfg.coplanar
        assert(all(cfg.phiDeg == 0) && all(ismember(mod(cfg.clockDeg, 360), [0 180])), ...
            'Coplanar mode requires phi=0 and clock=0/180.');
    end
end

function angles = local_angles(cfg, opt, reflective)
% Construct nominal angular samples; remove equivalent mirror incidences and chart duplicates.
    if reflective
        angles = [unique(abs(cfg.thetaDeg(:))), zeros(numel(unique(abs(cfg.thetaDeg(:)))), 1)];
    else
        [th, ph] = ndgrid(cfg.thetaDeg, cfg.phiDeg);
        keep = (th ~= 0 | ph == 0) & th >= opt.fit.thetaDeg(1) & th <= opt.fit.thetaDeg(end);
        angles = unique([th(keep), ph(keep); 0, 0], 'rows', 'stable');
    end
end

function [kg, tg, er, et] = local_flat_basis(th, ph, opt, c)
% Always return 3-by-N basis vectors and 1-by-N coefficients. Broadcast
% scalar inputs explicitly, and never operate on an empty force subset.
    th = double(th(:)).';
    ph = double(ph(:)).';
    if isscalar(th) && numel(ph) > 1
        th = repmat(th, size(ph));
    end
    if isscalar(ph) && numel(th) > 1
        ph = repmat(ph, size(th));
    end
    assert(~isempty(th) && numel(th) == numel(ph) && all(isfinite([th ph])), ...
        'Invalid nominal incidence query.');
    N = numel(th);
    kg = [-sind(th).*cosd(ph); sind(th).*sind(ph); cosd(th)];
    t = [cosd(th).*cosd(ph); -cosd(th).*sind(ph); sind(th)];
    z = zeros(1, N);
    if strcmp(opt.mode, 'reflective')
        eg = [z; z; 2*cosd(th).^2];
    else
        eg = eval_diffractive_hermite(opt.fit, th, ph);
    end
    assert(isequal(size(eg), [3, N]) && all(isfinite(eg(:))), ...
        'Nominal optical evaluator must return finite 3-by-N forces.');
    % Clock convention: azimuth of total flat optical force, including vanes.
    eg = eg + [z; z; 2*cosd(th).^2*4*c.ref.l^2/c.ref.L^2];
    er = reshape(sum(kg .* eg, 1), 1, N);
    d = eg - kg .* er;
    et = reshape(vecnorm(d, 2, 1), 1, N);
    tg = t;
    idx = find(et > 1e-12);
    if ~isempty(idx)
        tg(:, idx) = bsxfun(@rdivide, d(:, idx), reshape(et(idx), 1, []));
    end
end

function local_basis_preflight(opt, c, id)
% Scalar, all-normal, mixed row/column and scalar-expansion cases for
% every optical model. No huge coefficient arrays copied or modified.
    a = 23;
    if strcmp(opt.mode, 'hermite')
        a = min([a, -opt.fit.thetaDeg(1)/2, opt.fit.thetaDeg(end)/2]);
    end
    th = [-a 0 a 0];
    ph = [0 0 30 0];
    [K, T, R, E] = local_flat_basis(th, ph, opt, c);
    assert(isequal(size(K), [3 4]) && isequal(size(T), [3 4]) && ...
        isequal(size(R), [1 4]) && isequal(size(E), [1 4]), 'Batched basis shape error.');
    for i = 1:numel(th)
        [k, t, r, e] = local_flat_basis(th(i), ph(i), opt, c);
        assert(norm(K(:, i) - k) + norm(T(:, i) - t) + abs(R(i) - r) + abs(E(i) - e) < 1e-11, ...
            'Scalar/batch mismatch for %s.', id);
    end
    [Kn, Tn, Rn, En] = local_flat_basis(zeros(3, 1), 0, opt, c);
    [k, t, r, e] = local_flat_basis(0, 0, opt, c);
    assert(norm(Kn - repmat(k, 1, 3), 'fro') + norm(Tn - repmat(t, 1, 3), 'fro') + ...
        norm(Rn - r, inf) + norm(En - e, inf) < 1e-11, 'Normal-incidence batch mismatch for %s.', id);
    [Kc, Tc, Rc, Ec] = local_flat_basis(th(:), ph(:), opt, c);
    assert(norm(Kc - K, 'fro') + norm(Tc - T, 'fro') + norm(Rc - R, inf) + norm(Ec - E, inf) < 1e-11, ...
        'Column-input basis mismatch for %s.', id);
    assert(max(abs(vecnorm(K, 2, 1) - 1)) < 1e-12 && ...
        max(abs(vecnorm(T, 2, 1) - 1)) < 1e-12 && max(abs(sum(K .* T, 1))) < 1e-3, ...
        'Invalid nominal attitude basis for %s.', id);
    % The mirror specifically exercises the all-zero and mixed-force masks.
    if strcmp(opt.mode, 'reflective')
        assert(e < 1e-12 && norm(k - [0; 0; 1]) < 1e-12 && norm(t - [1; 0; 0]) < 1e-12, ...
            'Reflective normal-incidence fallback failed.');
        assert(E(1) > 1e-12 && E(2) < 1e-12 && E(3) > 1e-12, ...
            'Reflective mixed-force mask regression failed.');
    end
    fprintf('%s optical basis preflight: scalar/batch/normal cases PASS.\n', id);
end

function local_memory_report(files)
% Low available physical memory does not imply that MATLAB cannot page,
% but it makes process parallelism and large fit loads risky/slow.
    if ~ispc || isempty(files)
        return;
    end
    try
        [~, m] = memory;
        avail = m.PhysicalMemory.Available / 2 ^ 30;
        largest = 0;
        for k = 1:numel(files)
            d = dir(files(k));
            largest = max(largest, d.bytes / 2 ^ 30);
        end
        fprintf('Available physical RAM %.2f GiB; largest surrogate on disk %.2f GiB.\n', avail, ...
            largest);
        if avail < largest + 1
            warning('RUN_flexible_subl1_equilibria:LowRAM', ...
                ['Low available RAM: each process may hold a fit; MATLAB may page heavily. ' ...
                'Close unnecessary applications/pools or restart MATLAB if loading is slow.']);
        end
    catch ME
        fprintf('Memory report unavailable: %s\n', ME.message);
    end
end

function r = local_radial_seed(er, c)
% Solve the flat radial point-model balance to obtain an initial guess only.
    aS = c.muS * 1e9 / (c.Omega ^ 2 * c.R0 ^ 3);
    aE = c.muE * 1e9 / (c.Omega ^ 2 * c.R0 ^ 3);
    f = @(x)x - (aS - c.kappa * er) / x ^ 2 + aE / (1 - x) ^ 2 - c.indirect * aE;
    if f(.05) * f(.9999) < 0
        r = fzero(f, [.05, .9999]);
    else
        r = .95;
    end
end

function seeds = local_seeds(radial, et, clock, cfg)
% Local radial and distinct near-Earth/interior geometric seeds. The
% transverse offsets are only guesses; no rigid roots or continuation.
    a = [0; cosd(clock); sind(clock)];
    b = [0; -sind(clock); cosd(clock)];
    if et < 1e-12
        off = .003;
    else
        off = .02;
    end
    seeds = [[radial; 0; 0], [.97; 0; 0]-off*a, [.99; 0; 0]+.005*a, [.88; 0; 0]-.05*a];
    if cfg.seedMode == "wide"
        seeds = [seeds, [.75; 0; 0]+.15*a, [.95; 0; 0]+.03*b, [.95; 0; 0]-.03*b, [.60; 0; 0]-.25*a];
    end
    seeds = max(cfg.lower + 1e-8, min(cfg.upper - 1e-8, seeds));
end

function [A, E] = local_attitude(r, kg, tg, clock)
% Map the body optical basis into the heliocentric rotating basis at r/R0.
    % er: radial, et: in-plane azimuthal, eb: completes the rotating basis.
    % kg and tg are the corresponding prescribed optical-frame directions.
    er = r / norm(r);
    et = [-r(2); r(1); 0] / hypot(r(1), r(2));
    eb = cross(er, et);
    E = [er, et, eb];
    tr = cosd(clock) * et + sind(clock) * eb;
    A = [er, tr, cross(er, tr)] * [kg, tg, cross(kg, tg)].';
end

function [st, ok] = local_evaluate(r, A, c, opt, flex, details, qGuess)
% Body-frame state at fixed heliocentric rotating-frame position. No Euler
% angle singularities: A maps material/body coordinates into rotating axes.
    if nargin < 7
        qGuess = [];
    end
    st = struct();
    ok = false;
    r = r(:);
    rho = A.' * (c.R0 * r);
    earth = A.' * [c.R0; 0; 0];
    om = A.' * [0; 0; c.Omega];
    v = cross(om, rho);
    V = [v; om; c.zero];
    p = c.M * V;
    % Native force assembly conventions from reference_EoM_optical.m, with
    % positions already in body axes. Gravity and vanes independent of q.
    rm = rho + c.mesh.tc;
    rb = rho + c.mesh.bc;
    rc = rho + c.rcu;
    rp = rho + c.ref.r_p;
    fm = 1e3 * (gravity(rm * 1e-3, zeros(3, 1), c.mm, c.muS) + gravity(rm * 1e-3, earth * 1e-3, c.mm, ...
        c.muE));
    fb = 1e3 * (gravity(rb * 1e-3, zeros(3, 1), c.mb, c.muS) + gravity(rb * 1e-3, earth * 1e-3, c.mb, ...
        c.muE));
    fc = 1e3 * (gravity(rc * 1e-3, zeros(3, 1), c.ref.m_c, c.muS) + gravity(rc * 1e-3, earth * 1e-3, ...
        c.ref.m_c, c.muE));
    fp = 1e3 * (gravity(rp * 1e-3, zeros(3, 1), c.ref.m_p, c.muS) + gravity(rp * 1e-3, earth * 1e-3, ...
        c.ref.m_p, c.muE));
    fv = basic_SRP(rc, c.nvc, c.ref.l ^ 2, c.ref.S_0, c.ref.r_0);
    [Gf, Gm, Gq] = generalized_forces(c.n, c.mesh, c.ref, fm, fb, fc + fv, fp);
    % Corrected v1.3 inertial terms. Indirect acceleration (uniform) is applied
    % consistently to every generalized translation-coupled DOF, when enabled.
    aInd = -c.indirect * c.muE * 1e9 / c.R0 ^ 2 * (earth / c.R0);
    base = [Gf; Gm; Gq(c.eMask)] + c.M(:, 1:3) * aInd - c.D * V - ...
        [cross(om, p(1:3)); cross(v, p(1:3))+cross(om, p(4:6)); c.Mev*cross(om, v)];
    q = c.zero;
    if flex && ~isempty(qGuess)
        q = qGuess(:);
    end
    [s, valid] = local_load(q, base, rho, c, opt, flex);
    if ~valid
        return;
    end
    if flex
        for it = 1:40
            if s.elasticCorrectionInf < c.cfg.elasticTol && s.elasticAccelInf < c.cfg.accelTol
                break;
            end
            merit = max(s.elasticCorrectionInf / c.cfg.elasticTol, s.elasticAccelInf / c.cfg.accelTol);
            accepted = false;
            for bt = 0:10
                qt = q + 2 ^ (-bt) * s.correction;
                [trial, valid] = local_load(qt, base, rho, c, opt, flex);
                if valid && max(trial.elasticCorrectionInf / c.cfg.elasticTol, ...
                    trial.elasticAccelInf / c.cfg.accelTol) < merit
                    q = qt;
                    s = trial;
                    accepted = true;
                    break;
                end
            end
            if ~accepted
                return;
            end
        end
        if s.elasticCorrectionInf >= c.cfg.elasticTol || s.elasticAccelInf >= c.cfg.accelTol
            return;
        end
    end
    st = s;
    st.q = q;
    ok = true;
    if details
        % Check the actual coupled rows after inserting the ideal trim load.
        % Rigid mode has suppressed elastic coordinates; check only rigid rows.
        bb = s.rhs;
        bb(4:6) = bb(4:6) + s.trim;
        check = c.M * [s.vdot; zeros(3, 1); s.qdd] - bb;
        if ~flex
            check = check(1:6);
        end
        st.loadClosure = norm(check, inf);
        assert(st.loadClosure < 1e-9 * (1 + norm(bb, inf)), 'Coupled acceleration/load closure failed.');
        qfull = zeros(numel(c.eMask), 1);
        qfull(c.eMask) = q;
        [Fmem, Mmem, ~, d] = compute_diffractive_srp(rho, qfull, opt);
        st.qfull = qfull;
        st.Fmem = Fmem;
        st.Mmem = Mmem;
        st.deltaM = d.deltaM;
        st.maxTheta = max(abs(d.thetaDeg));
        [~, E] = local_attitude(r, [0; 0; 1], [1; 0; 0], 0);
        scale = c.ref.S_0 * c.ref.L ^ 2 / (299792458 * norm(r) ^ 2);
        st.etaSun = E.' * A * (Fmem + sum(fv, 2)) / scale;  % whole optical craft / membrane reference area
    end
end

function [s, ok] = local_load(q, base, rho, c, opt, flex)
    % Assemble optical loads, eliminate translation and recover trim torque.
    s = struct();
    ok = false;
    qfull = zeros(numel(c.eMask), 1);
    qfull(c.eMask) = q;
    % Explicit front-face/chart guard for nonlinear trial states. No extrapolation.
    wx = (opt.Gx * qfull).';
    wy = (opt.Gy * qfull).';
    k = (rho + opt.rc);
    k = k ./ vecnorm(k, 2, 1);
    kn = sum(k .* [-wx; -wy; ones(size(wx))], 1) ./ sqrt(1 + wx .^ 2 + wy .^ 2);
    if any(~isfinite(kn) | kn <= 0)
        return;
    end
    if strcmp(opt.mode, 'hermite')
        % Check actual signed chart (not just abs(theta)).
        nh = [-wx; -wy; ones(size(wx))] ./ sqrt(1 + wx .^ 2 + wy .^ 2);
        oh = [zeros(size(wy)); ones(size(wy)); wy] ./ sqrt(1 + wy .^ 2);
        ph = cross(oh, nh, 1);
        kp = sum(ph .* k, 1);
        ko = sum(oh .* k, 1);
        sg = ones(size(kp));
        sg(kp > 0) = -1;
        th = sg .* atan2d(hypot(kp, ko), kn);
        az = atan2d(sg .* ko, abs(kp));
        az(kp == 0 & ko == 0) = 0;
        if any(~isfinite(th) | ~isfinite(az) | th < opt.fit.thetaDeg(1) | th > opt.fit.thetaDeg(end) | ...
                az < opt.fit.phiDeg(1) | az > opt.fit.phiDeg(end)),
            return;
        end
    end
    [F, G, Q] = compute_diffractive_srp(rho, qfull, opt);
    b = base + [F; G; Q(c.eMask)] - c.K * [zeros(6, 1); q];
    % Eliminate translational accelerations with prescribed angular accel=0.
    % The Schur complement is of the [translation,elastic] mass submatrix.
    if flex
        e = b(7:end) - c.Mev * (c.Mv \ b(1:3));
        qdd = c.Se \ e;
        s.correction = c.KD \ e;
        s.elasticCorrectionInf = norm(s.correction, inf);
        s.elasticAccelInf = norm(qdd, inf);
    else
        qdd = c.zero;
        s.correction = c.zero;
        s.elasticCorrectionInf = 0;
        s.elasticAccelInf = 0;
    end
    s.vdot = c.Mv \ (b(1:3) - c.M(1:3, 7:end) * qdd);
    % Pure body hub moment necessary to hold the attitude (no elastic work).
    s.trim = c.M(4:6, 1:3) * s.vdot + c.M(4:6, 7:end) * qdd - b(4:6);
    s.qdd = qdd;
    s.rhs = b;
    ok = all(isfinite([s.vdot; s.trim; s.correction]));
end

function [R, attempts, W] = local_collinear(c, opt, id, WC, workerCount)
% Preserve the original angle/radius multistart, independently per model.
    R = table();
    attempts = table();
    W = cell(0, 1);
    lo = -88;
    hi = 88;
    if strcmp(opt.mode, 'hermite')
        lo = max(lo, opt.fit.thetaDeg(1));
        hi = min(hi, opt.fit.thetaDeg(end));
    end
    thSeeds = c.cfg.collinearThetaSeeds(:).';
    thSeeds = thSeeds(thSeeds > lo & thSeeds < hi);
    Z = zeros(2, 0);
    assert(~isempty(thSeeds), 'No collinear seeds inside optical chart for %s.', id);
    [~, ~, ER, ~] = local_flat_basis(thSeeds, 0, opt, c);
    for kSeed = 1:numel(thSeeds)
        th0 = thSeeds(kSeed);
        r0 = local_radial_seed(ER(kSeed), c);
        Z(:, end + 1) = [r0; th0];  %#ok<AGROW>
        if c.cfg.seedMode == "wide"
            Z(:, end + 1) = [.98; th0];
        end  %#ok<AGROW>
    end
    for flex = [false true]
        label = "Rigid";
        if flex
            label = "Flexible";
        end
        nr = size(Z, 2);
        C = cell(nr, 1);
        if workerCount > 0
            parfor (k = 1:nr, workerCount)
                w = WC.Value;
                C{k} = local_col_task(Z(:, k), lo, hi, w.c, w.optical, flex);
            end
        else
            for k = 1:nr
                C{k} = local_col_task(Z(:, k), lo, hi, c, opt, flex);
            end
        end
        found = zeros(2, 0);
        for k = 1:nr
            d = C{k};
            z0 = Z(:, k);
            z = d.z;
            st = d.st;
            err = d.err;
            ec = d.ec;
            ea = d.ea;
            flag = d.flag;
            info = d.info;
            accept = d.accept;
            dupe = accept && any(abs(found(1, :) - z(1)) < c.cfg.rootTol & abs(found(2, :) - ...
                z(2)) < 1e-5);
            status = "failed";
            if accept
                status = "accepted";
            end
            if dupe
                status = "duplicate";
            end
            attempts = [attempts; table(id, label, z0(1), z0(2), z(1), z(2), err, ec, ea, flag, ...
                info.funcCount, status, 'VariableNames', {'caseID', 'model', 'seedR', ...
                'seedTheta_deg', 'R_over_R0', 'theta_deg', 'orbitalResidual_nd', ...
                'elasticCorrectionInf', 'elasticAccelInf', 'exitflag', 'evaluations', ...
                'status'})];  %#ok<AGROW>
            if ~accept || dupe
                continue;
            end
            found(:, end + 1) = z;
            q = st.qfull(1:c.nw);  %#ok<AGROW>
            R = [R; table(id, label, z(1), z(2), 0, min(q), max(q), max(abs(q)), st.maxTheta, ...
                st.etaSun(1), st.etaSun(2), st.etaSun(3), st.Mmem(2), st.Mmem(2)+st.deltaM(2), ...
                st.trim(1), st.trim(2), st.trim(3), norm(st.trim), err, ec, ea, flag, ...
                'VariableNames', {'caseID', 'model', 'R_over_R0', 'theta_deg', 'phi_deg', 'minW_m', ...
                'maxW_m', 'maxAbsW_m', 'maxAbsTheta_deg', 'etaRadial', 'etaTangential', 'etaCross', ...
                'My_mem_Nm', 'My_geom_Nm', 'trimX_Nm', 'trimY_Nm', 'trimZ_Nm', 'trimNorm_Nm', ...
                'orbitalResidual_nd', 'elasticCorrectionInf', 'elasticAccelInf', ...
                'exitflag'})];  %#ok<AGROW>
            W{end+1, 1} = st.qfull;  %#ok<AGROW>
        end
        fprintf('  %s / %s: %d collinear attitude-radius roots\n', id, label, size(found, 2));
    end
end

function d = local_col_task(z0, lo, hi, c, opt, flex)
% Solve one collinear radius/incidence seed and apply physical acceptance checks.
    [z, ~, ~, flag, info] = lsqnonlin(@(z)local_col_objective(z, c, opt, flex), z0, [.05; lo], ...
        [.9999; hi], c.opt);
    [st, ok, A] = local_col_state(z, c, opt, flex, true);
    err = Inf;
    ec = Inf;
    ea = Inf;
    if ok
        err = norm(A * st.vdot / c.g, inf);
        ec = st.elasticCorrectionInf;
        ea = st.elasticAccelInf;
    end
    accept = ok && err < c.cfg.orbitTol && ec < c.cfg.elasticTol && ea < c.cfg.accelTol && ...
        z(1) > 0 && z(1) < 1 - c.cfg.minEarthDistance;
    if ~accept
        st = struct();
    end
    d = struct('z', z, 'st', st, 'err', err, 'ec', ec, 'ea', ea, 'flag', flag, 'info', info, ...
        'accept', accept);
end

function f = local_col_objective(z, c, opt, flex)
% Return the three rotating-frame acceleration components for a collinear trial.
    [st, ok, A] = local_col_state(z, c, opt, flex, false);
    if ok
        f = A * st.vdot / c.g;
    else
        f = ones(3, 1) * (10 + abs(z(1)));
    end
end

function [st, ok, A] = local_col_state(z, c, opt, flex, details)
% Construct the signed nonconical incidence state on the Sun-Earth line.
    th = z(2);
    kg = [-sind(th); 0; cosd(th)];
    tg = [cosd(th); 0; sind(th)];
    r = [z(1); 0; 0];
    A = local_attitude(r, kg, tg, 0);
    [st, ok] = local_evaluate(r, A, c, opt, flex, details);
end

function T = local_match(R, tol)
% Group once by optical case and prescribed attitude. No cross-angle matches.
    % The match table refers to row indices in the original roots table.
    idx = find(R.model == "Flexible");
    N = numel(idx);
    rigidRow = nan(N, 1);
    dist = nan(N, 1);
    dr = nan(N, 1);
    reciprocal = false(N, 1);
    G = findgroups(R.caseID, R.theta_deg, R.phi_deg, R.clock_deg);
    % Sort/group indices once, avoiding a full table scan for every root.
    [~, ord] = sort(G);
    counts = accumarray(G, 1);
    bounds = [0; cumsum(counts)];
    slot = zeros(height(R), 1);
    slot(idx) = 1:N;
    P = [R.x R.y R.z];
    for g = 1:numel(counts)
        rows = ord(bounds(g) + 1:bounds(g + 1));
        a = rows(R.model(rows) == "Rigid");
        b = rows(R.model(rows) == "Flexible");
        if isempty(a) || isempty(b)
            continue;
        end
        for i = b(:).'
            k = slot(i);
            [d, jj] = min(vecnorm(P(a, :) - P(i, :), 2, 2));
            j = a(jj);
            [~, kk] = min(vecnorm(P(b, :) - P(j, :), 2, 2));
            rigidRow(k) = j;
            dist(k) = d;
            dr(k) = R.R_over_R0(i) - R.R_over_R0(j);
            reciprocal(k) = b(kk) == i;
        end
    end
    T = table(idx, rigidRow, R.caseID(idx), R.theta_deg(idx), R.phi_deg(idx), R.clock_deg(idx), dist, ...
        dr, reciprocal, dist < tol, ...
        'VariableNames', {'flexRow', 'rigidRow', 'caseID', 'theta_deg', 'phi_deg', 'clock_deg', ...
        'positionShift_R0', 'radiusShift_R0', 'mutualNearest', 'withinRootTol'});
end

function [T, pass] = local_pilot_audit(old, new)
% Compare both directions (missing and newly discovered roots), same model
% and attitude. Tolerances are regression screens, not continuum error bars.
    T = table();
    for type = ["spatial", "collinear"]
        if type == "spatial"
            A = old.roots;
            B = new.roots;
        else
            A = old.collinear;
            B = new.collinear;
        end
        if isempty(A) && isempty(B)
            continue;
        end
        for direction = ["v1.0_to_v1.1.3", "v1.1.3_to_v1.0"]
            if direction == "v1.0_to_v1.1.3"
                X = A;
                Y = B;
            else
                X = B;
                Y = A;
            end
            for i = 1:height(X)
                j = NaN;
                pos = Inf;
                ang = Inf;
                dw = Inf;
                de = Inf;
                dt = Inf;
                if ~isempty(Y)
                    cand = find(string(Y.caseID) == string(X.caseID(i)) & string(Y.model) == string(X.model(i)));
                    if type == "spatial"
                        cand = cand(Y.theta_deg(cand) == X.theta_deg(i) & Y.phi_deg(cand) == X.phi_deg(i) & Y.clock_deg(cand) == X.clock_deg(i));
                        if ~isempty(cand)
                            [pos, k] = min(vecnorm([Y.x(cand)-X.x(i), Y.y(cand)-X.y(i), ...
                                Y.z(cand)-X.z(i)], 2, 2));
                            j = cand(k);
                            ang = 0;
                        end
                    elseif ~isempty(cand)
                        [~, k] = min(abs(Y.theta_deg(cand) - X.theta_deg(i)));
                        j = cand(k);
                        pos = abs(Y.R_over_R0(j) - X.R_over_R0(i));
                        ang = abs(Y.theta_deg(j) - X.theta_deg(i));
                    end
                    if isfinite(j)
                        dw = abs(Y.maxAbsW_m(j) - X.maxAbsW_m(i));
                        de = norm([Y.etaRadial(j)-X.etaRadial(i); Y.etaTangential(j)-X.etaTangential(i); Y.etaCross(j)-X.etaCross(i)], inf);
                        dt = norm([Y.trimX_Nm(j)-X.trimX_Nm(i); Y.trimY_Nm(j)-X.trimY_Nm(i); Y.trimZ_Nm(j)-X.trimZ_Nm(i)], inf);
                    end
                end
                ok = pos <= 1e-7 && ang <= 1e-4 && dw <= 1e-5 && de <= 1e-6 && dt <= 1e-5;
                T = [T; table(type, direction, i, j, string(X.caseID(i)), string(X.model(i)), ...
                    X.theta_deg(i), pos, ang, dw, de, dt, ok, ...
                    'VariableNames', {'study', 'direction', 'sourceRow', 'matchRow', 'caseID', ...
                    'model', 'theta_deg', 'positionError_R0', 'angleError_deg', 'maxWError_m', ...
                    'etaError', 'trimError_Nm', 'pass'})];  %#ok<AGROW>
            end
        end
    end
    pass = ~isempty(T) && all(T.pass) && height(old.roots) == height(new.roots) && ...
        height(old.collinear) == height(new.collinear);
    for type = ["spatial", "collinear"]
        for direction = ["v1.0_to_v1.1.3", "v1.1.3_to_v1.0"]
            a = T.study == type & T.direction == direction;
            pass = pass && numel(unique(T.matchRow(a))) == nnz(a);
        end
    end
    fprintf('Pilot regression: spatial %d / %d, collinear %d / %d (new / old); %d/%d comparisons pass.\n', height(new.roots), height(old.roots), height(new.collinear), height(old.collinear), sum(T.pass), height(T));
end

function local_plots(out, dirName)
% Render the saved numerical quantities using the existing plotting conventions.
    T = out.roots;
    ids = unique(T.caseID, 'stable');
    C = lines(numel(ids));
    f = figure('Color', 'w', 'Position', [100 100 1250 800]);
    tl = tiledlayout(f, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    for j = 1:numel(ids)
        ax = nexttile(tl);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'on');
        a = T.caseID == ids(j) & T.model == "Rigid";
        b = T.caseID == ids(j) & T.model == "Flexible";
        scatter3(ax, T.x(a), T.y(a), T.z(a), 25, 'k', 'o', 'DisplayName', 'Rigid');
        scatter3(ax, T.x(b), T.y(b), T.z(b), 18, C(j, :), 'filled', 'DisplayName', 'Flexible');
        xlabel(ax, '$x/R_0$', 'Interpreter', 'latex');
        ylabel(ax, '$y/R_0$', 'Interpreter', 'latex');
        zlabel(ax, '$z/R_0$', 'Interpreter', 'latex');
        title(ax, strrep(strrep(ids(j), "HQ_", ""), "_Hermite", ""), 'Interpreter', 'none');
        view(ax, 35, 25);
        set(ax, 'FontSize', 15);
        legend(ax, 'Location', 'best');
    end
    local_save(f, dirName, 'rigid_flexible_locations');
    f = figure('Color', 'w', 'Position', [100 100 1200 520]);
    tl = tiledlayout(f, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    for k = 1:2
        ax = nexttile(tl);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'on');
        for j = 1:numel(ids)
            b = T.caseID == ids(j) & T.model == "Flexible";
            if k == 1
                y = 100 * T.maxAbsW_m(b);
            else
                y = 1e3 * T.trimNorm_Nm(b);
            end
            scatter(ax, T.R_over_R0(b), y, 16, C(j, :), 'filled', 'DisplayName', ...
                strrep(strrep(ids(j), "HQ_", ""), "_Hermite", ""));
        end
        xlabel(ax, '$R/R_0$', 'Interpreter', 'latex');
        if k == 1
            ylabel(ax, 'max $|w|$ [cm]', 'Interpreter', 'latex');
        else
            ylabel(ax, 'Required hub trim [mN m]');
        end
        set(ax, 'FontSize', 15);
        legend(ax, 'Location', 'best', 'Interpreter', 'none');
    end
    local_save(f, dirName, 'deformation_and_trim');
    if ~isempty(out.matches)
        U = out.matches;
        f = figure('Color', 'w', 'Position', [100 100 950 520]);
        ax = axes(f);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'on');
        for j = 1:numel(ids)
            b = U.caseID == ids(j) & U.mutualNearest & isfinite(U.positionShift_R0);
            if ~any(b)
                continue;
            end
            scatter(ax, T.R_over_R0(U.flexRow(b)), U.positionShift_R0(b), 20, C(j, :), 'filled', ...
                'DisplayName', ids(j));
        end
        xlabel(ax, '$R/R_0$', 'Interpreter', 'latex');
        ylabel(ax, 'Nearest reciprocal rigid root shift [$R_0$]', 'Interpreter', 'latex');
        set(ax, 'FontSize', 15);
        legend(ax, 'Location', 'best', 'Interpreter', 'none');
        local_save(f, dirName, 'position_shifts');
    end
end

function local_col_plot(T, dirName)
% Plot collinear radii and elastic deflections without changing root data.
    ids = unique(T.caseID, 'stable');
    C = lines(numel(ids));
    f = figure('Color', 'w', 'Position', [100 100 1250 530]);
    tl = tiledlayout(f, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    ax = nexttile(tl);
    hold(ax, 'on');
    grid(ax, 'on');
    box(ax, 'on');
    for j = 1:numel(ids)
        a = T.caseID == ids(j) & T.model == "Rigid";
        b = T.caseID == ids(j) & T.model == "Flexible";
        name = strrep(strrep(ids(j), "HQ_", ""), "_Hermite", "");
        scatter(ax, T.theta_deg(a), T.R_over_R0(a), 65, C(j, :), 'o', 'LineWidth', 1.3, ...
            'DisplayName', name + " rigid");
        scatter(ax, T.theta_deg(b), T.R_over_R0(b), 30, C(j, :), 'filled', 'DisplayName', name + ...
            " flexible");
    end
    xlabel(ax, '$\theta$ [deg]', 'Interpreter', 'latex');
    ylabel(ax, '$R/R_0$', 'Interpreter', 'latex');
    set(ax, 'FontSize', 15);
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
    ax = nexttile(tl);
    hold(ax, 'on');
    grid(ax, 'on');
    box(ax, 'on');
    for j = 1:numel(ids)
        b = T.caseID == ids(j) & T.model == "Flexible";
        scatter(ax, T.theta_deg(b), 100 * T.maxAbsW_m(b), 35, C(j, :), 'filled', 'DisplayName', ...
            strrep(strrep(ids(j), "HQ_", ""), "_Hermite", ""));
    end
    xlabel(ax, '$\theta$ [deg]', 'Interpreter', 'latex');
    ylabel(ax, 'max $|w|$ [cm]', 'Interpreter', 'latex');
    set(ax, 'FontSize', 15);
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
    local_save(f, dirName, 'collinear_equilibria');
end

function local_save(f, d, n)
% Write MATLAB figure and PNG under the original output names.
    savefig(f, fullfile(d, [n '.fig']));
    exportgraphics(f, fullfile(d, [n '.png']), 'Resolution', 220);
end
