function test_diffractive_srp(fitFile)
% TEST_DIFFRACTIVE_SRP - Verify the membrane radiation-pressure model and its derivatives.
% Tests reference geometry, analytical optical laws, virtual work,
% Hermite interpolation, assembled Jacobians, singular-chart handling
% and deformed-arm diagnostics using deterministic test cases.
%
% Input:
%     fitFile - Optional Hermite MAT path or compatible coefficient struct
%               for additional tests of an actual optical representation.
%               With no input, only synthetic fixtures are used.
%
% Outputs:
%     No return value. Prints test results and raises an error if an
%     assertion fails. Production coefficient data are not modified.

    %% 1. Flat membrane and limiting cases

    fprintf('\n--- Diffractive SRP v1.1 verification ---\n');
    ref = struct('L', 100, 'S_0', 1368, 'r_0', 1.496e11);
    mesh = local_mesh(ref.L);
    p = mesh.p;
    reflected = initialize_diffractive_srp(mesh, ref, [], 'Mode', 'reflective');
    transmitted = initialize_diffractive_srp(mesh, ref, [], 'Mode', 'transmissive');
    nq = reflected.nq;
    nw = reflected.nw;
    ne = reflected.ne;
    q = zeros(nq, 1);
    rho = [0; 0; ref.r_0];
    [F, M, Q, d] = compute_diffractive_srp(rho, q, reflected);
    assert(max(abs(d.p - repmat([1; 0; 0], 1, ne)), [], 'all') < 1e-14);
    assert(max(abs(d.o - repmat([0; 1; 0], 1, ne)), [], 'all') < 1e-14);
    assert(max(abs(d.n - repmat([0; 0; 1], 1, ne)), [], 'all') < 1e-14);
    F0 = 2 * ref.S_0 / reflected.c * ref.L ^ 2;
    assert(abs(F(3) - F0) < 1e-12 * F0 && norm(F(1:2)) < 1e-15 && norm(M) < 1e-12);
    assert(abs(sum(Q) - F(3)) < 1e-14 && all(Q(nw + 1:end) == 0));
    assert(max(abs(d.areaRatio - 1)) == 0 && all(d.deltaM == 0));
    [Ft, Mt, Qt] = compute_diffractive_srp(rho, q, transmitted);
    assert(all([Ft; Mt; Qt] == 0));
    fprintf('PASS: flat geometry, reflection, transmission, force assembly.\n');

    %% 2. Affine deformation and virtual work

    % Affine transverse displacement: all elements share one material frame.
    wx = 0.12;
    wy = -0.07;
    q(1:nw) = wx * p(1, :).' + wy * p(2, :).' + 0.3;
    q(nw + 1:end) = randn_local(nq - nw);
    rho = ref.r_0 * [0.21; 0.14; 1];
    [F, M, Q, d] = compute_diffractive_srp(rho, q, reflected);
    n = [-wx; -wy; 1];
    n = n / norm(n);
    o = [0; 1; wy];
    o = o / norm(o);
    pp = cross(o, n);
    assert(max(abs(d.wx - wx)) < 1e-14 && max(abs(d.wy - wy)) < 1e-14);
    assert(max(abs(d.n - n), [], 'all') < 1e-14 && max(abs(d.o - o), [], 'all') < 1e-14 && ...
        max(abs(d.p - pp), [], 'all') < 1e-14);
    % Independent direct loop: deformed edge normal, specular law, nodal assembly.
    [Fref, Mref, Qref] = local_reference(mesh, ref, rho, q);
    local_close([F; M; Q], [Fref; Mref; Qref], 1e-12, 1e-13, 'Independent reflective law');
    % Virtual work with independent triangle barycentric integration.
    drho = [0.13; -0.08; 0.27];
    dtheta = [-0.02; 0.04; 0.03];
    dq = randn_local(nq);
    work = 0;
    for i = 1:ne
        for k = 1:3
            node = mesh.t(k, i);
            r = [p(:, node); 0];
            dr = drho + cross(dtheta, r) + [0; 0; dq(node)];
            work = work + dot(d.Fe(:, i), dr) / 3;
        end
    end
    local_close(F.' * drho + M.' * dtheta + Q.' * dq, work, 1e-12, 1e-13, 'Virtual work');
    fprintf('PASS: tilted material frame, independent reflective loads, virtual work.\n');

    %% 3. Hermite interpolation and input checks

    % Known bicubic coefficients with nonconstant force components. Compare
    % vectorized evaluator to independent cell polynomial and degree derivatives.
    fit = local_fit(false);
    optical = initialize_diffractive_srp(mesh, ref, fit, 'Mode', 'hermite');
    th = [-80, -25, 0, 12.5, 80, 89, -89];
    ph = [-90, -30, 0, 19.5, 90, -70, 41];
    [E, Dt, Dp] = eval_diffractive_hermite(fit, th, ph);
    for i = 1:numel(th)
        [e, dt, dp] = local_scalar_eval(fit, th(i), ph(i));
        local_close([E(:, i); Dt(:, i); Dp(:, i)], [e; dt; dp], 1e-13, 1e-13, ...
            'Hermite scalar reference');
    end
    [~, dt, dp] = eval_diffractive_hermite(fit, 12.5, 19.5);
    h = 1e-4;
    dt_fd = (eval_diffractive_hermite(fit, 12.5 + h, 19.5) - ...
        eval_diffractive_hermite(fit, 12.5 - h, 19.5)) / (2 * h);
    local_close(dt, dt_fd, 1e-8, 1e-10, 'Hermite theta derivative');
    dp_fd = (eval_diffractive_hermite(fit, 12.5, 19.5 + h) - ...
        eval_diffractive_hermite(fit, 12.5, 19.5 - h)) / (2 * h);
    local_close(dp, dp_fd, 1e-8, 1e-10, 'Hermite phi derivative');
    local_must_error(@()eval_diffractive_hermite(fit, 89.01, 0), 'outside sampled domain');
    local_must_error(@()compute_diffractive_srp(-rho, q, optical), 'Back-side');
    local_must_error(@()compute_diffractive_srp(rho, q(1:nw), optical), '');
    fprintf('PASS: vectorized Hermite values, derivatives, strict domain/state checks.\n');

    %% 4. Assembled optical Jacobian

    % Compare analytical assembled Jacobians to central differences of the
    % complete generalized force vector, not to the local derivative code.
    for model = {reflected, optical}
        model = model{1};
        J = linearize_diffractive_srp(rho, q, model, 'Method', 'analytic');
        f = @(r, a)local_stack(r, a, model);
        Jr = zeros(6 + nq, 3);
        Jq = zeros(6 + nq, nq);
        hR = norm(rho) * 1e-5;
        hQ = 1e-4;
        for j = 1:3
            e = zeros(3, 1);
            e(j) = hR;
            Jr(:, j) = (f(rho + e, q) - f(rho - e, q)) / (2 * hR);
        end
        for j = 1:nq
            e = zeros(nq, 1);
            e(j) = hQ;
            Jq(:, j) = (f(rho, q + e) - f(rho, q - e)) / (2 * hQ);
        end
        local_close(J.rho, Jr, 2e-6, 1e-20, 'Global rho Jacobian');
        local_close(full(J.q), Jq, 2e-6, 1e-10, 'Global q Jacobian');
        assert(issparse(J.q) && nnz(J.q(:, nw + 1:end)) == 0 && nnz(J.q(6 + nw + 1:end, :)) == 0);
        % Attitude derivative at fixed inertial position, C -> exp(-[dtheta]x) C.
        e = [0.3; -0.4; 0.5];
        e = e / norm(e);
        hA = 1e-5;
        X = [0, -e(3), e(2); e(3), 0, -e(1); -e(2), e(1), 0];
        da = (f(expm(-hA * X) * rho, q) - f(expm(hA * X) * rho, q)) / (2 * hA);
        local_close(J.attitudeBody * e, da, 2e-6, 1e-9, 'Body attitude Jacobian');
        Jfd = linearize_diffractive_srp(rho, q, model, 'Method', 'physical-fd');
        local_close(J.rho, Jfd.rho, 2e-6, 1e-20, 'Physical FD rho Jacobian');
        local_close(full(J.q), full(Jfd.q), 2e-6, 1e-10, 'Physical FD q Jacobian');
    end
    fprintf('PASS: sparse analytic and physical-FD Jacobians, body attitude derivative.\n');

    %% 5. Singular charts and deformed-arm diagnostic

    % Force at a seam and normal: constant local material force gives a smooth
    % physical response, but the signed chart is singular. Check explicit FD.
    constant = initialize_diffractive_srp(mesh, ref, local_fit(true), 'Mode', 'hermite');
    q = zeros(nq, 1);
    rho = [0; 0; ref.r_0];
    % Place one centroid exactly on the sunline (without altering mesh).
    rho(1:2) = -mesh.tc(1:2, 1);
    [~, ~, ~, d] = compute_diffractive_srp(rho, q, constant);
    assert(d.thetaDeg(1) == 0 && d.phiDeg(1) == 0);
    local_must_error(@()linearize_diffractive_srp(rho, q, constant, 'Method', 'analytic'), ...
        'Analytic angular Jacobian');
    J = linearize_diffractive_srp(rho, q, constant, 'Method', 'physical-fd');
    assert(J.audit.fdChecksPerformed && J.audit.maxMixedRatio <= 1);
    % Near normal chart seam is exact at another state with nonzero k_o.
    rho(2) = rho(2) + 0.2 * ref.r_0;
    [~, ~, ~, d] = compute_diffractive_srp(rho, q, constant);
    assert(abs(d.phiDeg(1)) == 90);
    local_must_error(@()linearize_diffractive_srp(rho, q, constant, 'Method', 'analytic'), ...
        'Analytic angular Jacobian');
    J = linearize_diffractive_srp(rho, q, constant, 'Method', 'physical-fd');
    assert(J.audit.maxMixedRatio <= 1);
    % Nonzero lateral force yields a first-order deformed-arm correction.
    q(1:nw) = 0.5;
    [~, M, ~, d] = compute_diffractive_srp(rho, q, constant);
    local_close(d.deltaM, sum(cross([zeros(2, ne); 0.5*ones(1, ne)], d.Fe, 1), 2), 1e-12, 1e-14, ...
        'Moment-arm correction');
    assert(norm(d.deltaM) > 0 && all(isfinite(M)));
    fprintf('PASS: chart singularity policy, physical-FD checks, moment-arm diagnostic.\n');
    %% 6. Optional actual-atlas verification

    if nargin > 0
        % Real-atlas test is explicit and does not replace independent FMM validation.
        actual = initialize_diffractive_srp(mesh, ref, fitFile, 'Mode', 'hermite');
        rho = ref.r_0 * [0.13; 0.09; 1];
        q = zeros(nq, 1);
        [F, M, Q, d] = compute_diffractive_srp(rho, q, actual);
        for i = 1:ne
            [e, ~, ~] = local_scalar_eval(actual.fit, d.thetaDeg(i), d.phiDeg(i));
            local_close(d.eta_g(:, i), e, 1e-12, 1e-13, 'Actual atlas scalar reference');
        end
        assert(all(isfinite([F; M; Q])));
        local_check_chart(d);
        J = linearize_diffractive_srp(rho, q, actual, 'Method', 'analytic');
        Jfd = linearize_diffractive_srp(rho, q, actual, 'Method', 'physical-fd');
        local_close(J.rho, Jfd.rho, 2e-4, 1e-20, 'Actual atlas rho Jacobian');
        local_close(full(J.q), full(Jfd.q), 2e-4, 1e-9, 'Actual atlas q Jacobian');
        % An inclined membrane also queries the full two-angle atlas.
        q(1:nw) = 0.015 * p(1, :).' - 0.01 * p(2, :).';
        [F, M, Q, d] = compute_diffractive_srp(rho, q, actual);
        assert(all(isfinite([F; M; Q])));
        local_check_chart(d);
        for i = 1:ne
            [e, ~, ~] = local_scalar_eval(actual.fit, d.thetaDeg(i), d.phiDeg(i));
            local_close(d.eta_g(:, i), e, 1e-12, 1e-13, 'Tilted actual atlas');
        end
        fprintf('PASS: actual Hermite atlas, conical chart and regular-chart derivatives.\n');
    end
    fprintf('ALL REQUESTED DIFFRACTIVE SRP TESTS PASSED.\n');
end

function mesh = local_mesh(L)
% Travis's exact n=2 connectivity, including alternating diagonals.
    n = 2;
    nn = 3;
    [px, py] = meshgrid(0:n, 0:n);
    p = [reshape(px.', [], 1), reshape(py.', [], 1)].' / n * L - [L/2; L/2];
    tr1 = [1, 1, 3, 3; nn+2, nn+1, 2, nn+2; 2, nn+2, nn+2, nn+3];
    tr2 = [tr1(:, 3:4)+nn-1, tr1(:, 1:2)+nn+1];
    t = [tr1, tr2];
    b = [1, 5, 3, 5; 10, 11, 13, 14; 5, 9, 5, 7; 11, 12, 14, 15];
    tc = zeros(3, size(t, 2));
    for i = 1:size(t, 2)
        tc(:, i) = [mean(p(:, t(:, i)), 2); 0];
    end
    mesh = struct('p', p, 't', t, 'b', b, 'tc', tc);
end

function [F, M, Q] = local_reference(mesh, ref, rho, q)
    F = zeros(3, 1);
    M = F;
    Q = zeros(size(q));
    for i = 1:size(mesh.t, 2)
        ids = mesh.t(:, i);
        r = [mesh.p(:, ids); zeros(1, 3)];
        s = r + [zeros(2, 3); q(ids).'];
        v = cross(s(:, 1) - s(:, 2), s(:, 3) - s(:, 2));
        if v(3) < 0
            v = -v;
        end
        n = v / norm(v);
        a = norm(cross(r(:, 2) - r(:, 1), r(:, 3) - r(:, 1))) / 2;
        rr = rho + mean(r, 2);
        k = rr / norm(rr);
        fe = a * 2 * ref.S_0 / 299792458 * (ref.r_0 / norm(rr)) ^ 2 * dot(k, n) ^ 2 * n;
        F = F + fe;
        M = M + cross(mean(r, 2), fe);
        Q(ids) = Q(ids) + fe(3) / 3;
    end
end

function fit = local_fit(constant)
% Artificial polynomial surfaces in local (s,t) cell coordinates. They
% are not claimed to model a physical grating; constant case is smooth.
    th = [-89; -30; 0; 30; 89];
    ph = [-90, -45, 0, 45, 90];
    u = sind(th);
    fit = struct('schema', 'material_force_hermite_v1', 'method', 'bicubic-hermite', ...
        'frame', 'grating_dynamics_p_o_n', 'doCosScale', true, 'phiPeriodic', false, ...
        'coordTheta', 'sin', 'thetaDeg', th, 'phiDeg', ph, 'uTheta', u);
    name = {'surface_p', 'surface_o', 'surface_n'};
    for k = 1:3
        C = zeros(4, 4, numel(th) - 1, numel(ph) - 1);
        for j = 1:numel(ph) - 1
            for i = 1:numel(th) - 1
                a = u(i);
                b = ph(j) / 90;
                du = u(i + 1) - a;
                dv = (ph(j + 1) - ph(j)) / 90;
                % eta = base + l*u + m*v + g*u*v + h*u^2; exactly bicubic.
                base = [0.2, 0, 0.6];
                l = 0.03 * k;
                m = 0.02 * k;
                g = 0.01 * k;
                h = 0.02 * k;
                if constant
                    l = 0;
                    m = 0;
                    g = 0;
                    h = 0;
                end
                C(1, 1, i, j) = base(k) + l * a + m * b + g * a * b + h * a * a;
                C(2, 1, i, j) = du * (l + g * b + 2 * h * a);
                C(1, 2, i, j) = dv * (m + g * a);
                C(2, 2, i, j) = g * du * dv;
                C(3, 1, i, j) = h * du ^ 2;
            end
        end
        fit.(name{k}) = struct('coeff', C, 'thetaDeg', th, 'phiDeg', ph, 'uTheta', u, 'coordTheta', ...
            'sin');
    end
end

function [e, dt, dp] = local_scalar_eval(fit, th, ph)
% Independent scalar polynomial evaluation for the interpolation regression.
    u = sind(th);
    i = discretize(u, fit.uTheta);
    j = discretize(ph, fit.phiDeg);
    du = fit.uTheta(i + 1) - fit.uTheta(i);
    dv = fit.phiDeg(j + 1) - fit.phiDeg(j);
    s = (u - fit.uTheta(i)) / du;
    t = (ph - fit.phiDeg(j)) / dv;
    a = [1, s, s^2, s^3];
    b = [1; t; t^2; t^3];
    names = {'surface_p', 'surface_o', 'surface_n'};
    e = zeros(3, 1);
    dt = e;
    dp = e;
    for k = 1:3
        C = fit.(names{k}).coeff(:, :, i, j);
        e(k) = a * C * b;
        dt(k) = [0, 1, 2*s, 3*s^2] * C * b * cosd(th) * pi / 180 / du;
        dp(k) = a * C * [0; 1; 2*t; 3*t^2] / dv;
    end
end

function a = local_stack(r, q, optical)
% Stack all generalized optical loads for finite-difference comparison.
    [F, M, Q] = compute_diffractive_srp(r, q, optical);
    a = [F; M; Q];
end

function local_close(a, b, rtol, atol, name)
% Apply the existing combined absolute/relative test tolerance.
    err = max(abs(a(:) - b(:)));
    lim = atol + rtol * max(abs(b(:)));
    assert(err <= lim, '%s failed: abs error %.3g > %.3g.', name, err, lim);
end

function local_must_error(fun, part)
% Require a failing call and, if supplied, an expected error-message fragment.
    try
        fun();
    catch ME
        assert(isempty(part) || contains(ME.message, part), ...
            'Unexpected error: %s', ME.message);
        return
    end
    error('Expected an error: %s', part);
end

function x = randn_local(n)
% Reproducible arbitrary test vector without changing caller RNG state.
    x = sin((1:n).' * sqrt(2)) + 0.2 * cos((1:n).' * sqrt(3));
end

function local_check_chart(d)
% Independent forward evaluation of the signed angular convention.
    th = d.thetaDeg;
    ph = d.phiDeg;
    k = [-sind(th).*cosd(ph); sind(th).*sind(ph); cosd(th)];
    local_close(k, d.k_g, 1e-12, 1e-13, 'Conical angle inversion');
    assert(any(abs(ph) > 1e-6), 'Expected conical incidence in test fixture.');
end
