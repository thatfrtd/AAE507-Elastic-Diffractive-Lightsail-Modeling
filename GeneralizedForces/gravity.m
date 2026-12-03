function [f] = gravity(rho, rho_0, m, mu)
%GRAVITY Summary of this function goes here
%   Detailed explanation goes here
arguments
    rho
    rho_0
    m
    mu
end

f = -mu * m ./ vecnorm(rho - rho_0, 2, 1) .^ 3 .* (rho - rho_0);

end