function [K_red, M_red] = apply_fixed_center_bc(n, K, M)
%APPLY_FIXED_CENTER_BC Summary of this function goes here
%   Detailed explanation goes here
arguments
    n
    K
    M
end

% Create boundary conditions
delta_i = boolean(ones(n ^ 2 + 4 * n + 9, 1));
delta_i(6 + n ^ 2 / 2 + n + 1) = 0; % get rid of rows and columns for this guy - center w = 0
delta_i(6 + n / 2 + 1 + (n + 1) ^ 2) = 0; % get rid of rows and columns for this guy - center phi boom 1 = 0
delta_i(6 + n + n / 2 + 2 + (n + 1) ^ 2) = 0; % get rid of rows and columns for this guy - center phi boom 2 = 0

K_red = K(delta_i, delta_i);
M_red = M(delta_i, delta_i);

end