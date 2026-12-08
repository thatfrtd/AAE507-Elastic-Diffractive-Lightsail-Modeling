function [eta, dTheta, dPhi] = eval_diffractive_hermite(fit, thetaDeg, phiDeg)
% EVAL_DIFFRACTIVE_HERMITE - Evaluate the material-frame force coefficient using bicubic Hermite interpolation.
% Uses sin(theta) and phi as interpolation coordinates within the sampled
% angular domain, without extrapolation, clipping or wrapping.
%
% Inputs:
%     fit      - Validated material-frame Hermite coefficient structure.
%     thetaDeg - Signed incidence angle [deg], scalar or numeric array.
%     phiDeg   - Conical incidence angle [deg], scalar or matching array.
%                A scalar input is expanded to the size of the other angle.
%
% Outputs:
%     eta    - Force coefficients c*F/(S*A), 3-by-N in p/o/n order.
%     dTheta - Optional derivative of eta with respect to theta [per deg].
%     dPhi   - Optional derivative of eta with respect to phi [per deg].
%
% N is the number of angular queries. The normalization includes the
% projected incidence cosine.

    %% 1. Identify the interpolation cell for every query

    assert(isnumeric(thetaDeg) && isnumeric(phiDeg), 'Incidence angles must be numeric.');
    if isscalar(thetaDeg)
        thetaDeg = repmat(thetaDeg, size(phiDeg));
    elseif isscalar(phiDeg)
        phiDeg = repmat(phiDeg, size(thetaDeg));
    end
    assert(isequal(size(thetaDeg), size(phiDeg)), 'Query shapes must agree.');
    th = double(thetaDeg(:)).';
    ph = double(phiDeg(:)).';
    assert(isreal(th) && isreal(ph) && all(isfinite([th, ph])), ...
        'Nonfinite/complex incidence.');
    assert(strcmp(fit.coordTheta, 'sin'), 'Expected sin(theta) interpolation.');
    assert(all(th >= fit.thetaDeg(1) & th <= fit.thetaDeg(end)) && ...
        all(ph >= fit.phiDeg(1) & ph <= fit.phiDeg(end)), ...
        'Incidence outside sampled domain; no extrapolation.');

    % The existing fit uses u=sin(theta) and v=phi in degrees internally.
    u = sind(th);
    ug = fit.uTheta(:).';
    pg = fit.phiDeg(:).';
    i = discretize(u, ug);
    j = discretize(ph, pg);
    assert(all(isfinite([i, j])), 'Invalid Hermite cell indices.');

    %% 2. Polynomial coordinates and tensor-product basis

    du = ug(i + 1) - ug(i);
    dv = pg(j + 1) - pg(j);
    s = (u - ug(i)) ./ du;
    t = (ph - pg(j)) ./ dv;

    % Each 4x4 coefficient matrix occupies 16 contiguous MATLAB entries.
    % Gather only queried cells, rather than copying the full coefficient map.
    idx = (1:16).' + 16 * ((i - 1) + (numel(ug) - 1) * (j - 1));
    U = [ones(size(s)); s; s.^2; s.^3];
    V = [ones(size(t)); t; t.^2; t.^3];
    B = reshape(reshape(U, 4, 1, []) .* reshape(V, 1, 4, []), 16, []);
    eta = zeros(3, numel(th));
    dTheta = [];
    dPhi = [];

    % Differentiate the polynomial basis, including the coordinate chain rule
    % ds/dtheta = cos(theta)*pi/(180*du) and dt/dphi = 1/dv.
    if nargout > 1
        Us = [zeros(size(s)); ones(size(s)); 2*s; 3*s.^2] .* ...
            (cosd(th) * pi / 180 ./ du);
        Vt = [zeros(size(t)); ones(size(t)); 2*t; 3*t.^2] ./ dv;
        Bt = reshape(reshape(Us, 4, 1, []) .* reshape(V, 1, 4, []), 16, []);
        Bp = reshape(reshape(U, 4, 1, []) .* reshape(Vt, 1, 4, []), 16, []);
        dTheta = eta;
        dPhi = eta;
    end

    %% 3. Evaluate all three material-frame components

    % The dot product over 16 entries is the batched form of U.'*A*V.
    names = {'surface_p', 'surface_o', 'surface_n'};
    for k = 1:3
        A = reshape(fit.(names{k}).coeff(idx), 16, []);
        eta(k, :) = sum(A .* B, 1);
        if nargout > 1
            dTheta(k, :) = sum(A .* Bt, 1);
            dPhi(k, :) = sum(A .* Bp, 1);
        end
    end
    assert(all(isfinite(eta(:))) && all(isfinite(dTheta(:))) && ...
        all(isfinite(dPhi(:))), 'Nonfinite Hermite evaluation.');
end
