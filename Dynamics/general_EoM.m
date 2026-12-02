function [xdot] = general_EoM(x, n, K, M, D, GF, GM, GQ)
%GENERAL_EOM Summary of this function goes here
%   Detailed explanation goes here
arguments
    x
    n
    K
    M
    D
    GF
    GM
    GQ
end
Delta = x(1 : (6 + (n + 1) ^ 2 + 2 * (n + 1)));
theta = x(4:6);
V = x((6 + (n + 1) ^ 2 + 2 * (n + 1) + 1) : end);
v = V(1:3);
omega = V(4:6);

% Kinematics
E = [cos(theta(3)), cos(theta(1)) * sin(theta(3)), 0; ...
     -sin(theta(3)), cos(theta(1)) * cos(theta(3)), 0; ...
     0, -sin(theta(1)), 1]; % Euler angle shenanigans

Deltadot = zeros(size(Delta));
Deltadot(1:3) = -skewm(omega) * Delta(1:3) + v;
Deltadot(4:6) = E \ omega;
Deltadot(7:end) = V(7:end);

% Dynamics
Dcons = zeros(6, 6);
Dcons(1:3, 1:3) = skewm(v);
Dcons(4:6, 1:3) = skewm(v);
Dcons(4:6, 4:6) = skewm(omega);
MDcal = D;
MDcal(1:6, :) = MDcal(1:6, :) + Dcons * M(1:6, :);
MU = [GF; GM; GQ];
Vdot = M \ (-K * Delta - MDcal * V + MU);

% Package
xdot = [Deltadot; Vdot];

end