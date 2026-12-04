function [M, Mm] = assemble_mass_matrix(n, mesh, ref, beam_mass_formulation)
%ASSEMBLE_MASS_MATRIX Summary of this function goes here
%   Detailed explanation goes here
arguments
    n
    mesh
    ref
    beam_mass_formulation = "consistent" % "consistent" or "lumped"
end
t = mesh.t; 
b = mesh.b;

% Ingredients
% All mass matrices are flattened to only contain upper diagonal
% elements (since they are symmetric matrices)
ame = (ref.L / n) ^ 2 / 2;
mme = ref.sigma_m * ref.t_m * ame;
Mme = mme / 12 * [2, 1, 1, 2, 1, 2];
ind3 = [1, 1, 1, 2, 2, 3;
        1, 2, 3, 2, 3, 3];

Lbe = ref.L_b / n;
mbe = ref.sigma_b * Lbe * pi * (ref.r_b ^ 2 - (ref.r_b - ref.t_b) ^ 2);
Mbe_cons = mbe / 420 * [156, 22 * Lbe, 54, -13 * Lbe, 4 * Lbe ^ 2, 13 * Lbe, -3 * Lbe ^ 2, 156, -22 * Lbe, 4 * Lbe ^ 2];
Mbe_lump = mbe / 2 * [1, 0, 0, 0, 0, 0, 0, 1, 0, 0];
if beam_mass_formulation == "consistent"
    Mbe = Mbe_cons;
elseif beam_mass_formulation == "lump"
    Mbe = Mbe_lump;
end
ind4 = [1, 1, 1, 1, 2, 2, 2, 3, 3, 4;
        1, 2, 3, 4, 2, 3, 4, 3, 4, 4];

% Rigid body terms
m = ref.m_p + ref.m_c * 4 + mme * 2 * n ^ 2 + mbe * 2 * n;
S_tilde_p = ref.m_p * skewm(ref.r_p);
S_tilde_c = zeros(3, 3);
for i = 1 : 4
    S_tilde_c = S_tilde_c + ref.m_c * skewm(ref.r_c(:, i));
end
S_tilde_m = zeros(3, 3);
for i = 1 : 2 * n ^ 2
    S_tilde_m = S_tilde_m + mme * skewm(mesh.tc(:, i));
end
S_tilde_b = zeros(3, 3);
for i = 1 : 2 * n
    S_tilde_b = S_tilde_b + mbe * skewm(mesh.bc(:, i));
end
S_tilde = S_tilde_p + S_tilde_c + S_tilde_m + S_tilde_b;

J_p = ref.m_p * skewm(ref.r_p) * skewm(ref.r_p)';
J_c = zeros(3, 3);
for i = 1 : 4
    J_c = J_c + ref.m_c * skewm(ref.r_c(:, i)) * skewm(ref.r_c(:, i))';
end
J_m = zeros(3, 3);
for i = 1 : 2 * n ^ 2
    J_m = J_m + mme * skewm(mesh.tc(:, i)) * skewm(mesh.tc(:, i))';
end
J_b = zeros(3, 3);
for i = 1 : 2 * n
    J_b = J_b + mbe * skewm(mesh.bc(:, i)) * skewm(mesh.bc(:, i))';
end
J = J_p + J_c + J_m + J_b;

% Values the paper got:
% m = 73.0747 kg
% S_tilde = skewm([0, 0, 2])
% J = diag([46536.6 46536.2 93072])

% Mixed rigid body - elastic terms
am = [0, 0, 0;
      0, 0, 0;
      1 / 3, 1 / 3, 1 / 3] * mme;
bm = [0, 0, 0, 0;
      0, 0, 0, 0;
      1 / 2, Lbe / 12, 1 / 2, -Lbe / 12] * mbe;

% Global matrix
% Element matrix
% Plates
Mm= zeros((n + 1) ^ 2, (n + 1) ^ 2);
for i = 1 : 2 * n ^ 2
    for j = 1 : size(ind3, 2)
        ib1 = min(t(ind3(1, j), i), t(ind3(2, j), i));
        ib2 = max(t(ind3(1, j), i), t(ind3(2, j), i));
        Mm(ib1, ib2) = Mm(ib1, ib2) + Mme(j);
    end
end

% Beams
Mb = zeros((n + 1) ^ 2 + 2 * (n + 1), (n + 1) ^ 2 + 2 * (n + 1));
for i = 1 : 2 * n
    for j = 1 : size(ind4, 2)
        i1 = min(b(ind4(1, j), i), b(ind4(2, j), i));
        i2 = max(b(ind4(1, j), i), b(ind4(2, j), i));
        Mb(i1, i2) = Mb(i1, i2) + Mbe(j);
    end
end

% Combine element matrices
Me = Mb;
Me(1 : (n + 1) ^ 2, 1 : (n + 1) ^ 2) = Me(1 : (n + 1) ^ 2, 1 : (n + 1) ^ 2) + Mm;

% Control Vanes
cf = ref.l / (2 * ref.L_b / n);
udot_c_psi = [1, (n + 1) ^ 2, n + 1, (n ^ 2 + n + 1); 
              1, n + 1, n + 2, 2 * (n + 1)];
udot_c_psi(2, :) = udot_c_psi(2, :) + (n + 1) ^ 2;
udot_c_psc = [1, 1, 1, 1;
              -cf, cf, -cf, cf];
for i = 1 : 4
    Me(udot_c_psi(1, i), udot_c_psi(1, i)) = Me(udot_c_psi(1, i), udot_c_psi(1, i)) + ref.m_c * udot_c_psc(1, i) ^ 2;
    imin = min(udot_c_psi(1, i), udot_c_psi(2, i));
    imax = max(udot_c_psi(1, i), udot_c_psi(2, i));
    Me(imin, imax) = Me(imin, imax) + ref.m_c * udot_c_psc(1, i) * udot_c_psc(2, i);
    Me(udot_c_psi(2, i), udot_c_psi(2, i)) = Me(udot_c_psi(2, i), udot_c_psi(2, i)) + ref.m_c * udot_c_psc(2, i) ^ 2;
end

% Rigid body terms
Mrb = zeros(6, 6);
Mrb(1:3, 1:3) = m * eye(3);
Mrb(4:6, 4:6) = J;
Mrb(1:3, 4:6) = -S_tilde;

% Mixed rigid body - elastic terms (DON'T FORGET CONTROL VANE CONTRIBUTION)
Mrbe = zeros(6, (n + 1) ^ 2 + 2 * (n + 1));
for i = 1 : 2 * n ^ 2
    Mrbe(3, t(:, i)) = Mrbe(3, t(:, i)) + am(3, :);
    Mrbe(4:6, t(:, i)) = Mrbe(4:6, t(:, i)) + skewm(mesh.tc(:, i)) * am;
end
for i = 1 : 2 * n
    Mrbe(3, b(:, i)) = Mrbe(3, b(:, i)) + bm(3, :);
    Mrbe(4:6, b(:, i)) = Mrbe(4:6, b(:, i)) + skewm(mesh.bc(:, i)) * bm;
end
for i = 1 : 4
    Mrbe(3, udot_c_psi(1:2, i)) = Mrbe(3, udot_c_psi(1:2, i)) + ref.m_c * udot_c_psc(1:2, i)';
    Mrbe(4:6, udot_c_psi(1, i)) = Mrbe(4:6, udot_c_psi(1, i)) + ref.m_c * skewm(ref.r_c(:, i)) * [0; 0; udot_c_psc(1, i)];
    Mrbe(4:6, udot_c_psi(2, i)) = Mrbe(4:6, udot_c_psi(2, i)) + ref.m_c * skewm(ref.r_c(:, i)) * [0; 0; udot_c_psc(2, i)];
end

% Reflect to get full matrix
Mm = Mm + triu(Mm, 1)';

M = zeros(n ^ 2 + 4 * n + 9, n ^ 2 + 4 * n + 9);
M(1:6, 1:6) = Mrb;
M(7:end, 7:end) = Me;
M(1:6, 7:end) = Mrbe;
M = M + triu(M, 1)';

end