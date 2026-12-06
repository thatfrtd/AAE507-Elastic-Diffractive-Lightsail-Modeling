function J = linearize_diffractive_srp(rho, q, optical, varargin)
% LINEARIZE_DIFFRACTIVE_SRP - Differentiate the assembled membrane optical generalized forces.
% Applies the chain rule through local element geometry and optical
% response to obtain derivatives of [F; M; Q] in body components.
%
% Inputs:
%     rho     - Sun-to-hub position in body axes [m], three components.
%     q       - Full elastic coordinate vector (including constrained DOFs).
%     optical - Model from initialize_diffractive_srp.
%     Method  - Required name-value option: 'analytic' or 'physical-fd'.
%               Optional name-value settings specify chart tolerance,
%               finite-difference steps and consistency tolerances.
%
% Output:
%     J.rho          - Position Jacobian, (6+nq)-by-3.
%     J.q            - Sparse elastic Jacobian, (6+nq)-by-nq.
%     J.attitudeBody - Derivative for infinitesimal body rotation [rad]
%                      at fixed inertial position, not Euler angles.
%     J.audit        - Differentiation method and consistency checks.
%
% No automatic derivative-method fallback is used. Gravity and vane loads
% are excluded.

    %% 1. Explicit differentiation method

    p = inputParser;
    addParameter(p, 'Method', '', @(x) ischar(x) || isstring(x));
    addParameter(p, 'ChartTolerance', 1e-10, ...
        @(x) isscalar(x) && isfinite(x) && x > 0);
    addParameter(p, 'PositionRelativeStep', 1e-6, ...
        @(x) isscalar(x) && isfinite(x) && x > 0 && x < 1);
    addParameter(p, 'SlopeStep', 1e-5, ...
        @(x) isscalar(x) && isfinite(x) && x > 0);
    addParameter(p, 'FDRelativeTolerance', 0.02, ...
        @(x) isscalar(x) && isfinite(x) && x > 0);
    addParameter(p, 'FDAbsoluteTolerance', 1e-5, ...
        @(x) isscalar(x) && isfinite(x) && x > 0);
    parse(p, varargin{:});
    opt = p.Results;
    method = validatestring(opt.Method, {'analytic', 'physical-fd'});

    % Differentiate only the five physical inputs of each element. The same
    % local force kernel is used in compute_diffractive_srp.
    [~, ~, df, audit] = compute_element_srp(rho, q, optical, method, opt);

    %% 2. Assemble derivatives with respect to heliocentric body position

    ne = optical.ne;
    Jrho = zeros(6 + optical.nq, 3);
    for j = 1:3
        dFe = df(:, :, j) .* optical.A0;
        Jrho(:, j) = [sum(dFe, 2); ...
            sum(cross(optical.rc, dFe, 1), 2); ...
            optical.H * df(3, :, j).'];
    end

    %% 3. Assemble derivatives with respect to the elastic coordinates

    % Local force derivatives with respect to the two displacement gradients.
    Fx = df(:, :, 4) .* optical.A0;
    Fy = df(:, :, 5) .* optical.A0;
    Mx = cross(optical.rc, Fx, 1);
    My = cross(optical.rc, Fy, 1);

    % Chain rule through wx=Gx*q and wy=Gy*q. Rigid-body rows can be dense;
    % the elastic block retains the local support of the FE shape functions.
    Jrigid = sparse([Fx; Mx]) * optical.Gx + ...
        sparse([Fy; My]) * optical.Gy;
    Jelastic = optical.H * ( ...
        spdiags(df(3, :, 4).', 0, ne, ne) * optical.Gx + ...
        spdiags(df(3, :, 5).', 0, ne, ne) * optical.Gy);
    J = struct('rho', Jrho, 'q', [Jrigid; Jelastic], 'audit', audit);

    %% 4. Body attitude sensitivity at fixed inertial position

    % delta rho = [rho]_x * delta theta_body. This is not an Euler-angle
    % Jacobian; the attitude kinematic mapping belongs to the dynamics code.
    r = double(rho(:));
    Rskew = [0, -r(3), r(2); r(3), 0, -r(1); -r(2), r(1), 0];
    J.attitudeBody = J.rho * Rskew;
end
