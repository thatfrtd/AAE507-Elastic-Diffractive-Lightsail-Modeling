function [p, t] = construct_mesh(n, L)
%CONSTRUCT_MESH Summary of this function goes here
%   Detailed explanation goes here
arguments
    n
    L
end

if mod(n, 2) ~= 0
    error("Discretization level n is not even")
end

nn = n + 1;
[px, py] = meshgrid(0:n, 0:n);
p = [reshape(px', [], 1), reshape(py', [], 1)] / n * L;

t = [];
tr1 = [     1,      1,      3,      3; 
       nn + 2, nn + 1,      2, nn + 2; 
            2, nn + 2, nn + 2, nn + 3];
tr2 = [tr1(:, 3:4) + nn - 1, tr1(:, 1:2) + nn + 1];
for i = 1 : (n / 2)
    a = 2 * (i - 1) * nn;
    t1 = tr1 + a;
    t2 = tr2 + a;
    for j = 2 : (n / 2)
        b = 2 * (j - 1);
        t1 = [t1, tr1 + a + b];
        t2 = [t2, tr2 + a + b];
    end
    t = [t, t1, t2];
end
end