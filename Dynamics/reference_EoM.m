function [xdot] = reference_EoM(t, x, uc_beta, uc_delta, K, M, D, n, mesh, ref, mu, r_0, bc_mask)
%REFERENCE_EOM Summary of this function goes here
%   Detailed explanation goes here
arguments
    t
    x
    uc_beta
    uc_delta
    K
    M
    D
    n
    mesh
    ref
    mu % [km3 / s2]
    r_0 % [km]
    bc_mask
end
% Put x into full form by subbing boundary conditions in (assuming bc values
% are zero)
x_full = zeros(2 * (6 + (n + 1) ^ 2 + 2 * (n + 1)), 1);
x_full([bc_mask; bc_mask]) = x;

% Extract states
r = x_full(1:3);
theta = x_full(4:6);
w = x_full(7:(6 + (n + 1) ^ 2 + 2 * (n + 1)));

% Convert
C = make_R(theta(3), 3) * make_R(theta(1), 1) * make_R(theta(2), 2);
rho = C * r;

%% Calculate distributed forces
f_m = zeros(3, 2 * n ^ 2);
f_b = zeros(3, 2 * n);
f_c = zeros(3, 4);
f_p = zeros(3, 1);

rho_m = rho + mesh.tc;
n_hat_m = sail_normals(mesh.t, w, mesh.tri_n_1, mesh.tri_n_2, mesh.tri_n_3, mesh.tri_n_cons);

[r_cu, n_hat_c] = control_vane_centers_normals(ref.uc_alpha, uc_beta, uc_delta, ref.l, ref.r_c);
rho_c = rho + r_cu;

% Gravity
for body = 1 : numel(mu)
    rho_0 = C * r_0(:, body); % Rotate reference position into body frame
    f_m = f_m + 1e3 * gravity(rho_m * 1e-3, rho_0, ref.sigma_m * ref.t_m * (ref.L / n) ^ 2 / 2, mu(body));
    f_b = f_b + 1e3 * gravity((rho + mesh.bc) * 1e-3, rho_0, ref.sigma_b * ref.L_b / n * pi * (ref.r_b ^ 2 - (ref.r_b - ref.t_b) ^ 2), mu(body));
    f_c = f_c + 1e3 * gravity(rho_c * 1e-3, rho_0, ref.m_c, mu(body));
    f_p = f_p + 1e3 * gravity((rho + ref.r_p) * 1e-3, rho_0, ref.m_p, mu(body));
end

% SRP (only on sail surface and control vanes)
% SHOULD THESE NEGATIVE SIGNS BE HERE? MAKES SHAPE LOOK GOOD...
f_m = f_m + -basic_SRP(rho_m, n_hat_m, (ref.L / n) ^ 2 / 2);
f_c = f_c + -basic_SRP(rho_c, n_hat_c, ref.l ^ 2);

%% Calculate generalized forces
[GF, GM, GQ_full] = generalized_forces(n, mesh, ref, f_m, f_b, f_c, f_p);
% Use bc_mask to mask out DoF eliminated by boundary conditions
GQ = GQ_full(bc_mask(7:end));

%% Evaluate coupled EoM
xdot = general_EoM(x, K, M, D, GF, GM, GQ);

end