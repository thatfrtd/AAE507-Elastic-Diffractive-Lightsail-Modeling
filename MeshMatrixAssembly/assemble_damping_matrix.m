function [D] = assemble_damping_matrix(K, M, zeta)
%ASSEMBLE_DAMPING_MATRIX Summary of this function goes here
%   Detailed explanation goes here
arguments
    K
    M
    zeta
end

% Solve eigenvalue problem
[V, D] = eig(K, M);
Dsort = sort(diag(D));
Dsort = Dsort(Dsort >= 0);
DLow = Dsort(7); % First 6 should be rigid body modes..

% Construct damping matrix
Lambda = DLow;
D = 2 * zeta / sqrt(Lambda) * K;

end