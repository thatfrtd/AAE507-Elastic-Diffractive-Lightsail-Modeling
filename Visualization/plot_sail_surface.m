function [] = plot_sail_surface(w, n, L, options)
%PLOT_SAIL_SURFACE Summary of this function goes here
%   Detailed explanation goes here
arguments
    w
    n
    L
    options.scaler = 1
    options.alpha = 0.5
    options.title = "Solar Sail Surface Deformation"
end
w_full = zeros((n + 1) ^ 2, 1);
w_full((1 : (n + 1) ^ 2) ~= n ^ 2 / 2 + n + 1) = w(1 : ((n + 1) ^ 2 - 1));

[X, Y] = meshgrid(linspace(-L/2, L/2, n+1));
Vmat = reshape(w_full, n+1, n+1).';

Z = Vmat * options.scaler;

figure
s = mesh(X, Y, Z, FaceAlpha=options.alpha);
s.FaceColor = 'interp';
axis equal
xlabel("X [m]")
ylabel("Y [m]")
zlabel("Z [m]")
title(options.title)
subtitle(sprintf("n = %.2g, Sail Deformation Magnified %.gX", n, options.scaler))

end