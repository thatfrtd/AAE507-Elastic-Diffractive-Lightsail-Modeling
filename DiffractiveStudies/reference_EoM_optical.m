function xdot = reference_EoM_optical(t, x, uc_beta, uc_delta, K, M, D, n, mesh, ref, mu, r_0, ...
    bc_mask, optical)
% REFERENCE_EOM_OPTICAL - Evaluate flexible sail dynamics with selectable membrane radiation pressure.
% Assembles gravity, membrane and reflective vane loads before evaluating
% the reference equations of motion. Uses undeformed areas and moment arms.
%
% Inputs:
%     t                 - Time [s], retained for interface compatibility.
%     x                 - Reduced state [rho; Euler angles; q; v; omega; qdot].
%                         Positions/displacements in metres, angles in radians.
%     uc_beta, uc_delta - Control-vane articulation angles [rad].
%     K, M, D           - Reduced stiffness, mass and damping matrices.
%     n, mesh, ref      - Mesh discretization, geometry and reference parameters.
%     mu                - Gravitational parameters [km^3/s^2].
%     r_0               - Gravitating-body positions [km], one column per body.
%     bc_mask           - Full logical configuration-coordinate mask.
%     optical           - Initialized optical model, or [] (default) for
%                         the reference reflective membrane law.
%
% Output:
%     xdot - State derivative in the same reduced ordering as x.
%
% This function uses the reference inertial formulation; the elastic
% translational transport correction is applied separately when required.

    if nargin < 14
        optical = [];
    end

    %% Restore the full state and body orientation
    assert(islogical(bc_mask) && iscolumn(bc_mask) && ...
        numel(x) == 2 * nnz(bc_mask), 'State size and logical boundary mask disagree.');
    x_full = zeros(2 * numel(bc_mask), 1);
    x_full([bc_mask; bc_mask]) = x;
    rho = x_full(1:3);
    theta = x_full(4:6);
    w = x_full(7:numel(bc_mask));
    C = make_R(theta(3), 3) * make_R(theta(1), 1) * make_R(theta(2), 2);

    %% Reference gravitational loads
    f_m = zeros(3, 2 * n ^ 2);
    f_b = zeros(3, 2 * n);
    f_c = zeros(3, 4);
    f_p = zeros(3, 1);
    rho_m = rho + mesh.tc;
    [r_cu, n_hat_c] = control_vane_centers_normals(ref.uc_alpha, uc_beta, uc_delta, ref.l, ref.r_c);
    rho_c = rho + r_cu;
    for body = 1:numel(mu)
        rho_0 = C * r_0(:, body);
        f_m = f_m + 1e3 * gravity(rho_m * 1e-3, rho_0, ref.sigma_m * ref.t_m * (ref.L / n) ^ 2 / 2, ...
            mu(body));
        f_b = f_b + 1e3 * gravity((rho + mesh.bc) * 1e-3, rho_0, ref.sigma_b * ref.L_b / n * pi * ...
            (ref.r_b ^ 2 - (ref.r_b - ref.t_b) ^ 2), mu(body));
        f_c = f_c + 1e3 * gravity(rho_c * 1e-3, rho_0, ref.m_c, mu(body));
        f_p = f_p + 1e3 * gravity((rho + ref.r_p) * 1e-3, rho_0, ref.m_p, mu(body));
    end

    %% Membrane and vane radiation pressure
    if isempty(optical)
        nh = sail_normals(mesh.t, w, mesh.tri_n_1, mesh.tri_n_2, mesh.tri_n_3, mesh.tri_n_cons);
        f_m = f_m + basic_SRP(rho_m, nh, (ref.L / n) ^ 2 / 2, ref.S_0, ref.r_0);
    else
        assert(optical.n == n && optical.nq == numel(w), 'Optical model mesh mismatch.');
        % Element force densities -> newtons, exactly once.
        f_m = f_m + compute_element_srp(rho, w, optical) .* optical.A0;
    end
    f_c = f_c + basic_SRP(rho_c, n_hat_c, ref.l ^ 2, ref.S_0, ref.r_0);

    %% Assemble generalized forces and state derivatives
    [GF, GM, GQ_full] = generalized_forces(n, mesh, ref, f_m, f_b, f_c, f_p);
    xdot = general_EoM(x, K, M, D, GF, GM, GQ_full(bc_mask(7:end)));
end
