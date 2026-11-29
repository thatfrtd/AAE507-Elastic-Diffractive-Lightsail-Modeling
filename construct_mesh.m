function [mesh] = construct_mesh(n, L)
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
    nn1 = 2 * (i - 1) * nn;
    t1 = tr1 + nn1;
    t2 = tr2 + nn1;
    for j = 2 : (n / 2)
        nn2 = 2 * (j - 1);
        t1 = [t1, tr1 + nn1 + nn2];
        t2 = [t2, tr2 + nn1 + nn2];
    end
    t = [t, t1, t2];
end

b1p = 1 : (nn + 1) : nn ^ 2;
b1s = nn ^ 2 + (1 : nn);
b1 = [b1p(1 : n); 
      b1s(1 : n); 
      b1p(2 : (n + 1));
      b1s(2 : (n + 1))];

b2p = nn : n : nn ^ 2 - n;
b2s = nn ^ 2 + nn + (1 : nn);
b2 = [b2p(1 : n); 
      b2s(1 : n); 
      b2p(2 : (n + 1));
      b2s(2 : (n + 1))];

b = [b1, b2];

mesh.p = p;
mesh.t = t;
mesh.b = b;
end