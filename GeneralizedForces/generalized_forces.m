function [F, M, Q] = generalized_forces(n, mesh, ref, f_m, f_b, f_c, f_p)
%GENERALIZED_FORCES Summary of this function goes here
%   Detailed explanation goes here
arguments
    n
    mesh
    ref
    f_m
    f_b
    f_c
    f_p
end

F = zeros([3, 1]);
M = zeros([3, 1]);
Q = zeros([(n + 1) ^ 2 + 2 * (n + 1), 1]);

phi = [1 / 3; 1 / 3; 1 / 3];
psi = [1 / 2; 1 / 12; 1 / 2; -1 / 12];

% Sail surface
F = F + sum(f_m, 2);
for i = 1 : (2 * n ^ 2)
    M = M + skewm(mesh.tc(:, i)) * f_m(:, i);
    Q(mesh.t(:, i)) = Q(mesh.t(:, i)) + f_m(3, i) * phi;
end

% Booms
F = F + sum(f_b, 2);
for i = 1 : (2 * n)
    M = M + skewm(mesh.bc(:, i)) * f_b(:, i);
    Q(mesh.b(:, i)) = Q(mesh.b(:, i)) + f_b(3, i) * psi;
end

% Control vanes
cf = ref.l / (2 * ref.L_b / n);
u_c_psi = [1, (n + 1) ^ 2, n + 1, (n ^ 2 + n + 1); 
           1, n + 1, n + 2, 2 * (n + 1)];
u_c_psi(2, :) = u_c_psi(2, :) + (n + 1) ^ 2;
u_c_psc = [1, 1, 1, 1;
           -cf, cf, -cf, cf];
F = F + sum(f_c, 2);
for i = 1 : 4
    M = M + skewm(ref.r_c(:, i)) * f_c(:, i);
    Q(u_c_psi(1, :)) = Q(u_c_psi(1, :)) + f_c(3, i) * u_c_psc(1, :)';
    Q(u_c_psi(2, :)) = Q(u_c_psi(2, :)) + f_c(3, i) * u_c_psc(2, :)';
end

% Payload
F = F + f_p;
M = M + skewm(ref.r_p) * f_p;
% No payload influence on Q for this model

end