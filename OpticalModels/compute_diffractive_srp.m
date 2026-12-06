function [F, M, Q, detail] = compute_diffractive_srp(rho, q, optical)
% COMPUTE_DIFFRACTIVE_SRP - Assemble membrane solar radiation pressure into generalized loads.
% Integrates element force densities over reference areas using undeformed
% centroid moment arms and linear finite-element shape functions.
%
% Inputs:
%     rho     - Sun-to-hub position in body axes [m], three components.
%     q       - Full elastic coordinate vector (including constrained DOFs).
%     optical - Model from initialize_diffractive_srp.
%
% Outputs:
%     F      - Total membrane force in body axes [N], 3-by-1.
%     M      - Total membrane moment about the hub in body axes [N m], 3-by-1.
%     Q      - Generalized elastic load vector in full elastic ordering.
%              Membrane displacement rows are in N; slope rows are zero.
%     detail - Optional element data, area ratios and deformed-arm moment
%              correction (diagnostic only, not applied to M or Q).
%
% Gravity and control-vane loads are excluded.

    %% 1. Element force densities [N/m^2]

    if nargout > 3
        [f, detail] = compute_element_srp(rho, q, optical);
    else
        f = compute_element_srp(rho, q, optical);
    end

    %% 2. Generalized forces from virtual work

    % Integrate over the undeformed reference area and use undeformed centroids.
    Fe = f .* optical.A0;
    F = sum(Fe, 2);
    M = sum(cross(optical.rc, Fe, 1), 2);

    % The only elastic displacement DOFs loaded directly by the membrane are
    % the body-z nodal displacements. H includes area, 1/3 and connectivity.
    Q = optical.H * f(3, :).';

    %% 3. Optional diagnostics (not applied to the returned loads)

    if nargout > 3
        wc = (optical.W * double(q(:))).';
        detail.wc = wc;
        detail.f = f;
        detail.Fe = Fe;
        detail.areaRatio = sqrt(1 + detail.wx .^ 2 + detail.wy .^ 2);
        detail.deltaM = sum(cross([zeros(2, optical.ne); wc], Fe, 1), 2);
    end
end
