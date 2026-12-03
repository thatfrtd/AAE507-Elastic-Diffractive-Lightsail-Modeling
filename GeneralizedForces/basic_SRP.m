function [f] = basic_SRP(rho, n_hat, A)
%BASIC_SRP Summary of this function goes here
%   Detailed explanation goes here
arguments
    rho
    n_hat
    A
end

% Constants
S_0 = 1368;
c = 299792458; % [m / s] speed of light
rho_0 = 1.496e11; % [m] 1 AU

% Force
rho_mag = vecnorm(rho, 2, 1);
f = 2 * S_0 / c * (rho_0 ./ rho_mag) .^ 2 .* A .* dot(rho ./ rho_mag, n_hat, 1) .^ 2 .* n_hat;

end