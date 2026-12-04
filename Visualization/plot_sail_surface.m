function [] = plot_sail_surface(mesh, w, n, options)
%PLOT_SAIL_SURFACE Summary of this function goes here
%   Detailed explanation goes here
arguments
    mesh
    w
    n
    options.scaler = 1
    options.alpha = 0.5
    options.title = "Solar Sail Surface Deformation"
end
w_full = zeros((n + 1) ^ 2, 1);
w_full((1 : (n + 1) ^ 2) ~= n ^ 2 / 2 + n + 1) = w(1 : ((n + 1) ^ 2 - 1));

figure
p = patch('Faces',mesh.t','Vertices',[mesh.p', w_full * options.scaler], 'CData', w_full);
p.FaceColor = 'interp';
axis equal
grid on
view(3)
xlabel("X [m]")
ylabel("Y [m]")
zlabel("Z [m]")
title(options.title)
subtitle(sprintf("n = %.2g, Sail Deformation Magnified %.gX", n, options.scaler))

end