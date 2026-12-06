function [f, detail, df, audit] = compute_element_srp( ...
        rho, q, optical, method, opt)
% COMPUTE_ELEMENT_SRP - Evaluate solar radiation pressure on triangular membrane elements.
% Constructs the local material frame and incidence angles from the
% reference centroid and elastic slopes, then evaluates the optical law.
%
% Inputs:
%     rho     - Sun-to-hub position in body axes [m], three components.
%     q       - Full elastic coordinate vector (including constrained DOFs).
%     optical - Model from initialize_diffractive_srp.
%     method  - Optional derivative method: 'analytic' or 'physical-fd'.
%     opt     - Derivative tolerances and step sizes; required with method.
%
% Outputs:
%     f      - Body-frame force densities [N/m^2], 3-by-ne.
%     detail - Optional local frames, incidence angles [deg], irradiance,
%              displacement slopes and normalized force coefficients.
%     df     - Optional 3-by-ne-by-5 force-density derivatives with respect
%              to [rho_ix, rho_iy, rho_iz, w_x, w_y].
%     audit  - Derivative method and finite-difference consistency checks.
%
% Each column corresponds to one element. The force normalization uses
% reference area and already includes the projected incidence cosine.

    %% 1. Prepare the element state

    assert(isstruct(optical) && isfield(optical, 'schema') && ...
        strcmp(optical.schema, 'diffractive_srp_v1'), ...
        'Use initialize_diffractive_srp first.');
    assert(isscalar(optical), 'optical must be one initialized model.');
    validateattributes(rho, {'numeric'}, {'real', 'finite', 'vector', 'numel', 3});
    validateattributes(q, {'numeric'}, ...
        {'real', 'finite', 'vector', 'numel', optical.nq});

    rho = double(rho(:));
    q = double(q(:));

    % Undeformed centroid for illumination; slopes from linear FE interpolation.
    rho_i = rho + optical.rc;
    wx = (optical.Gx * q).';
    wy = (optical.Gy * q).';

    %% 2. Evaluate forces or explicitly requested local derivatives

    if nargin == 3
        assert(nargout <= 2, 'Specify a derivative method and options for df.');
        if nargout > 1
            [f, detail] = local_response(rho_i, wx, wy, optical);
        else
            f = local_response(rho_i, wx, wy, optical);
        end
    else
        assert(nargin == 5 && nargout >= 3, ...
            'Derivative evaluation requires method, options and df output.');
        switch method
            case 'analytic'
                [f, detail, df] = local_response( ...
                    rho_i, wx, wy, optical, opt.ChartTolerance);
                audit = struct('method', method, 'fdChecksPerformed', false);
            case 'physical-fd'
                [f, detail] = local_response(rho_i, wx, wy, optical);
                [df, audit] = local_fd(rho_i, wx, wy, optical, opt, f, detail);
            otherwise
                error('Unknown derivative method: %s.', method);
        end
    end

    if nargout > 1
        detail.wx = wx;
        detail.wy = wy;
    end
end

function [f, aux, df] = local_response(rho_i, wx, wy, optical, chart_tol)
% Evaluate independent elements, including perturbed physical inputs used
% in finite differences. No global mesh assembly occurs here.

    %% 3. Local material frame [p, o, n]

    ne = size(rho_i, 2);
    z = zeros(1, ne);
    one = ones(1, ne);

    % Positive-z graph normal and deformed material groove tangent.
    % The orientation is independent of the mesh node winding.
    a = [-wx; -wy; one];
    an = vecnorm(a, 2, 1);
    nh = a ./ an;
    b = [z; one; wy];
    bn = vecnorm(b, 2, 1);
    oh = b ./ bn;
    ph = cross(oh, nh, 1);

    %% 4. Solar illumination and conical incidence

    r = vecnorm(rho_i, 2, 1);
    assert(all(isfinite(r) & r > 0), 'Invalid heliocentric element position.');
    k = rho_i ./ r;
    S = optical.S0 * (optical.rho0 ./ r) .^ 2;
    scale = S / optical.c;

    % Project the incoming propagation vector onto the grating frame D.
    % These three dot products are the vectorized form of k_g = D.' * k.
    kp = sum(ph .* k, 1);
    ko = sum(oh .* k, 1);
    kn = sum(nh .* k, 1);
    assert(all(isfinite([kp, ko, kn])), 'Nonfinite local incidence.');
    bad = find(kn <= 0, 1);
    assert(isempty(bad), ...
        'Back-side/grazing illumination at element %d; not modeled.', bad);

    % Invert the signed FMM chart:
    % k_g = [-sin(theta)*cos(phi); sin(theta)*sin(phi); cos(theta)].
    % At the seam kp=0 use positive theta; at exact normal use (0,0).
    sigma = ones(1, ne);
    sigma(kp > 0) = -1;
    theta = sigma .* atan2d(hypot(kp, ko), kn);
    phi = atan2d(sigma .* ko, abs(kp));
    phi(kp == 0 & ko == 0) = 0;

    %% 5. Material-frame optical response

    switch optical.mode
        case 'hermite'
            if nargout > 2
                bad = find(abs(kp) <= chart_tol, 1);
                assert(isempty(bad), ...
                    ['Analytic angular Jacobian undefined/ill-conditioned ' ...
                    'at element %d. Use explicit physical-fd method ' ...
                    'and inspect its audit.'], bad);
                [eta, et, ep] = eval_diffractive_hermite( ...
                    optical.fit, theta, phi);
            else
                eta = eval_diffractive_hermite(optical.fit, theta, phi);
            end
        case 'reflective'
            % Perfect mirror: projected-area-scaled normal response.
            eta = [z; z; 2 * kn.^2];
        case 'transmissive'
            eta = zeros(3, ne);
        otherwise
            error('Unknown optical mode.');
    end

    %% 6. Rotate the optical force density into the body frame

    % f = (S/c) D eta_g. The Hermite atlas already contains cos(theta),
    % so multiplying by the incidence cosine again would be incorrect.
    v = ph .* eta(1, :) + oh .* eta(2, :) + nh .* eta(3, :);
    f = scale .* v;
    assert(all(isfinite(f(:))), 'Nonfinite optical force density.');

    if nargout > 1
        aux = struct('p', ph, 'o', oh, 'n', nh, 'k_g', [kp; ko; kn], ...
            'thetaDeg', theta, 'phiDeg', phi, 'eta_g', eta, 'S', S, ...
            'rho_i', rho_i);
    end
    if nargout < 3
        return
    end

    %% 7. Analytical element Jacobian (regular angular chart only)

    % Differentiate a unit vector h=a/|a| using
    % dh = (da - h*(h.'*da))/|a|. Each column below is a different element;
    % the five derivative directions are the local position and two slopes.
    df = zeros(3, ne, 5);
    for j = 1:5
        dn = zeros(3, ne);
        doh = dn;
        dk = dn;
        dscale = z;

        if j <= 3
            % Position perturbation: only irradiance and propagation change.
            e = zeros(3, 1);
            e(j) = 1;
            dk = (e - k .* k(j, :)) ./ r;
            dscale = -2 * scale .* k(j, :) ./ r;
        else
            % Slope perturbation: normal and (for wy) groove tangent rotate.
            da = zeros(3, 1);
            da(j - 3) = -1;
            dn = (da - nh .* sum(nh .* da, 1)) ./ an;
            if j == 5
                db = [0; 0; 1];
                doh = (db - oh .* sum(oh .* db, 1)) ./ bn;
            end
        end

        % Differentiate D and k_g = D.'*k.
        dp = cross(doh, nh, 1) + cross(oh, dn, 1);
        dkp = sum(dp .* k + ph .* dk, 1);
        dko = sum(doh .* k + oh .* dk, 1);
        dkn = sum(dn .* k + nh .* dk, 1);

        switch optical.mode
            case 'hermite'
                % Project dk_g onto the orthogonal angular tangent directions.
                % The resulting angle derivatives are converted to degrees,
                % matching the Hermite evaluator's per-degree derivatives.
                st = sind(theta);
                ct = cosd(theta);
                sp = sind(phi);
                cp = cosd(phi);
                dth = (-ct .* cp .* dkp + ct .* sp .* dko - st .* dkn) ...
                    * 180 / pi;
                dph = (sp .* dkp + cp .* dko) ./ st * 180 / pi;
                de = et .* dth + ep .* dph;
            case 'reflective'
                de = [z; z; 4 * kn .* dkn];
            case 'transmissive'
                de = zeros(3, ne);
        end

        % Product rule: irradiance, rotation of D, and variation of eta_g.
        dv = dp .* eta(1, :) + doh .* eta(2, :) + dn .* eta(3, :) + ...
            ph .* de(1, :) + oh .* de(2, :) + nh .* de(3, :);
        df(:, :, j) = dscale .* v + scale .* dv;
    end
    assert(all(isfinite(df(:))), 'Nonfinite optical derivatives.');
end

function [df, audit] = local_fd(rho_i, wx, wy, optical, opt, f0, aux)
% Explicit physical finite differences, with numerical differentiability
% checks. Perturb each of the five local inputs over all elements at once.
% This avoids O(nq) global force evaluations. Not a proof of C1 smoothness.

    %% 8. Coordinate derivatives at two step sizes

    ne = optical.ne;
    r = vecnorm(rho_i, 2, 1);
    scale = aux.S / optical.c;

    % Normalize position increments by local heliocentric distance and force
    % increments by S/c, giving comparable dimensionless derivative checks.
    unit = [repmat(r, 3, 1); ones(2, ne)];
    h = [repmat(opt.PositionRelativeStep, 3, 1); ...
        repmat(opt.SlopeStep, 2, 1)];
    df = zeros(3, ne, 5);
    normGrad = df;
    maxRefine = 0;
    maxOneSided = 0;
    maxMixed = 0;

    for j = 1:5
        dir = zeros(5, 1);
        dir(j) = 1;
        [a, b, one] = local_direction( ...
            dir, h(j, :), unit, rho_i, wx, wy, optical, f0, scale);
        [scoreR, idxR] = local_score(a, b, opt);
        [scoreO, idxO] = local_score(one(:, :, 1), one(:, :, 2), opt);
        assert(scoreR <= 1, ...
            'FD refinement failed: variable %d, element %d, tolerance ratio %.3g.', ...
            j, idxR, scoreR);
        assert(scoreO <= 1, ...
            'FD one-sided consistency failed: variable %d, element %d, tolerance ratio %.3g.', ...
            j, idxO, scoreO);
        normGrad(:, :, j) = b;

        % Convert the refined normalized derivative back to physical units.
        df(:, :, j) = b .* scale ./ unit(j, :);
        maxRefine = max(maxRefine, scoreR);
        maxOneSided = max(maxOneSided, scoreO);
    end

    %% 9. Mixed-direction differentiability checks

    % Coordinate-wise central differences can hide cusps at normal incidence.
    % Check two combinations of slopes and a combined position/slope direction
    % against the linear combination of the coordinate derivatives above.
    dirs = [0, 0, 1; 0, 0, 1; 0, 0, 0; 1, 1, 1; 1, -1, -1];
    for j = 1:size(dirs, 2)
        dir = dirs(:, j) / norm(dirs(:, j));
        active = find(dir ~= 0);
        step = min(h(active, :), [], 1);
        [a, b, one] = local_direction( ...
            dir, step, unit, rho_i, wx, wy, optical, f0, scale);
        expected = sum(normGrad .* reshape(dir, 1, 1, 5), 3);
        [s1, i1] = local_score(a, b, opt);
        [s2, i2] = local_score(one(:, :, 1), one(:, :, 2), opt);
        [s3, i3] = local_score(expected, b, opt);
        assert(s1 <= 1, ...
            'FD mixed refinement failed: direction %d, element %d.', j, i1);
        assert(s2 <= 1, ...
            'FD mixed one-sided check failed: direction %d, element %d.', j, i2);
        assert(s3 <= 1, ...
            'FD directional additivity failed: direction %d, element %d.', j, i3);
        maxRefine = max(maxRefine, s1);
        maxOneSided = max(maxOneSided, s2);
        maxMixed = max(maxMixed, s3);
    end

    audit = struct('method', 'physical-fd', 'fdChecksPerformed', true, ...
        'positionRelativeStep', opt.PositionRelativeStep, ...
        'slopeStep', opt.SlopeStep, ...
        'relativeTolerance', opt.FDRelativeTolerance, ...
        'absoluteTolerance', opt.FDAbsoluteTolerance, ...
        'maxRefinementRatio', maxRefine, 'maxOneSidedRatio', maxOneSided, ...
        'maxMixedRatio', maxMixed);
end

function [a, b, one] = local_direction( ...
        dir, h, unit, rho_i, wx, wy, optical, f0, scale)
% Central differences at h and h/2; one-sided differences at h/2.
    step = dir .* unit .* h;
    fp = local_shift(step, rho_i, wx, wy, optical);
    fm = local_shift(-step, rho_i, wx, wy, optical);
    a = (fp - fm) ./ (2 * h .* scale);

    step = step / 2;
    fp = local_shift(step, rho_i, wx, wy, optical);
    fm = local_shift(-step, rho_i, wx, wy, optical);
    b = (fp - fm) ./ (h .* scale);
    one = cat(3, (fp - f0) ./ (0.5 * h .* scale), ...
        (f0 - fm) ./ (0.5 * h .* scale));
end

function f = local_shift(step, rho_i, wx, wy, optical)
% Perturb physical local variables, never the signed angular coordinates.
    f = local_response(rho_i + step(1:3, :), ...
        wx + step(4, :), wy + step(5, :), optical);
end

function [score, element] = local_score(a, b, opt)
% Worst element error divided by its combined absolute/relative tolerance.
    err = vecnorm(a - b, 2, 1);
    lim = opt.FDAbsoluteTolerance + opt.FDRelativeTolerance * ...
        max(vecnorm(a, 2, 1), vecnorm(b, 2, 1));
    [score, element] = max(err ./ lim);
end
