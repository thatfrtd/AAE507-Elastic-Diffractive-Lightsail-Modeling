function [K, Km] = assemble_stiffness_matrix(n, mesh, ref)
%ASSEMBLE_STIFFNESS_MATRIX Summary of this function goes here
%   Detailed explanation goes here
arguments
    n
    mesh
    ref
end
t = mesh.t; 
b = mesh.b;

% Ingredients
% All stiffness matrices are flattened to only contain upper diagonal
% elements (since they are symmetric matrices)
Kme_bot = ref.T / 2 * [ 1, -1,  0, 2, -1, 1]; % even tris
Kme_top = ref.T / 2 * [ 1,  0, -1, 1, -1, 2]; % odd tris
ind3 = [1, 1, 1, 2, 2, 3;
        1, 2, 3, 2, 3, 3];

Lbe = ref.L_b / n;
Ibe = 1 / 64 * pi * ((ref.r_b * 2) ^ 4 - ((ref.r_b - ref.t_b) * 2) ^ 4); % [m4] Area moment of inertia of hollow rod
Kbe = ref.E_b * Ibe / Lbe ^ 3 * [12, 6 * Lbe, -12, 6 * Lbe, 4 * Lbe ^ 2, -6 * Lbe, 2 * Lbe ^ 2, 12, -6 * Lbe, 4 * Lbe ^ 2];
ind4 = [1, 1, 1, 1, 2, 2, 2, 3, 3, 4;
        1, 2, 3, 4, 2, 3, 4, 3, 4, 4];

% Global matrix
% Element matrix
Km = zeros((n + 1) ^ 2, (n + 1) ^ 2);
% Plates
for i = 1 : 2 : 2 * n ^ 2
    for j = 1 : size(ind3, 2)
        ib1 = min(t(ind3(1, j), i), t(ind3(2, j), i));
        ib2 = max(t(ind3(1, j), i), t(ind3(2, j), i));
        Km(ib1, ib2) = Km(ib1, ib2) + Kme_bot(j);

        it1 = min(t(ind3(1, j), i + 1), t(ind3(2, j), i + 1));
        it2 = max(t(ind3(1, j), i + 1), t(ind3(2, j), i + 1));
        Km(it1, it2) = Km(it1, it2) + Kme_top(j);
    end
end

% Beams
Kb = zeros((n + 1) ^ 2 + 2 * (n + 1), (n + 1) ^ 2 + 2 * (n + 1));
for i = 1 : 2 * n
    for j = 1 : size(ind4, 2)
        i1 = min(b(ind4(1, j), i), b(ind4(2, j), i));
        i2 = max(b(ind4(1, j), i), b(ind4(2, j), i));
        Kb(i1, i2) = Kb(i1, i2) + Kbe(j);
    end
end

% Combine elements
Ke = Kb;
Ke(1 : (n + 1) ^ 2, 1 : (n + 1) ^ 2) = Ke(1 : (n + 1) ^ 2, 1 : (n + 1) ^ 2) + Km;

% Reflect to get full matrix
Km = Km + triu(Km, 1)';

Ke = Ke + triu(Ke, 1)';
K = zeros(n ^ 2 + 4 * n + 9, n ^ 2 + 4 * n + 9);
K(7:end, 7:end) = Ke;

end