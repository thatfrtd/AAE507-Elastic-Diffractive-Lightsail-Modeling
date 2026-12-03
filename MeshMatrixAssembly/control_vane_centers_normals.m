function [r_cu, n_hat] = control_vane_centers_normals(alpha, beta, delta, l, r_c)
%CONTROL_VANE_CENTERS_NORMALS Summary of this function goes here
%   Detailed explanation goes here
arguments
    alpha
    beta
    delta
    l
    r_c
end

n_hat = zeros(3, 4);
r_cu = zeros(3, 4);
for i = 1 : 4
    CT = make_R(alpha(i), 3)' * make_R(beta(i), 1)' * make_R(delta(i), 2)';
    n_hat(:, i) = CT * [0; 0; 1];
    r_cu(:, i) = r_c(:, i) + CT * [l / 2; 0; 0];
end

end