function [K_red, M_red, bc_mask] = apply_fixed_center_bc(n, K, M)
%APPLY_FIXED_CENTER_BC Summary of this function goes here
%   Detailed explanation goes here
arguments
    n
    K
    M
end

% Create boundary conditions
bc_mask = boolean(ones((n + 1) ^ 2 + 2 * (n + 1) + 6, 1));
bc_mask(6 + n ^ 2 / 2 + n + 1) = 0; % get rid of rows and columns for this guy - center w = 0
bc_mask(6 + n / 2 + 1 + (n + 1) ^ 2) = 0; % get rid of rows and columns for this guy - center phi boom 1 = 0
bc_mask(6 + n + n / 2 + 2 + (n + 1) ^ 2) = 0; % get rid of rows and columns for this guy - center phi boom 2 = 0

K_red = K(bc_mask, bc_mask);
M_red = M(bc_mask, bc_mask);

end