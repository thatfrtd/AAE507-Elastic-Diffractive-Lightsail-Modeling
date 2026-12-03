function [n_hat] = sail_normals(t, w, tri_n_1, tri_n_2, tri_n_3, tri_n_cons)
%SAIL_NORMALS Summary of this function goes here
%   Detailed explanation goes here
arguments
    t
    w
    tri_n_1
    tri_n_2
    tri_n_3
    tri_n_cons
end

n = tri_n_1 .* w(t(1, :))' + tri_n_2 .* w(t(2, :))' + tri_n_3 .* w(t(3, :))' + tri_n_cons;
n_hat = n ./ vecnorm(n, 2, 1);

end