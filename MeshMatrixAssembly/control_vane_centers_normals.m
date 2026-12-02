function [n_hat, r_cu] = control_vane_centers_normals(C_3, beta, delta, l, r_c)
%CONTROL_VANE_CENTERS_NORMALS Summary of this function goes here
%   Detailed explanation goes here
arguments
    C_3
    beta
    delta
    l
    r_c
end

n_hat = zeros(3, 4);
r_cu = zeros(3, 4);
for i = 1 : 4
    CT = C_3(:, :, i)' * C_2(beta(i))' * C_1(delta(i))';
    n_hat(:, i) = CT * [0; 0; 1];
    r_cu(:, i) = r_c(:, i) + CT * [l / 2; 0; 0];
end

end