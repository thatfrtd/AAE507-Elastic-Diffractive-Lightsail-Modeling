function optical = initialize_diffractive_srp(mesh, ref, fit, varargin)
% INITIALIZE_DIFFRACTIVE_SRP - Prepare membrane geometry and optical force data for repeated evaluation.
% Constructs sparse finite-element gradient, centroid and load operators,
% and validates the selected force representation.
%
% Inputs:
%     mesh - Reference mesh with p, t, tc and b fields.
%     ref  - Reference parameters L [m], S_0 [W/m^2], r_0 [m].
%     fit  - Hermite coefficient struct or MAT path containing fit;
%            must be [] for analytical optical modes.
%     Mode - Required name-value option: 'hermite', 'reflective' or
%            'transmissive'. The latter two select analytical laws.
%
% Output:
%     optical - Model struct with reference geometry, sparse FE operators,
%               physical scales and the selected optical representation.
%
% Elastic coordinates are ordered as membrane nodal displacements followed
% by boom slopes, including constrained coordinates.

    %% 1. Validate the mechanical interface

    p = inputParser;
    addParameter(p, 'Mode', '', @(x) ischar(x) || isstring(x));
    parse(p, varargin{:});
    mode = validatestring(p.Results.Mode, ...
        {'hermite', 'reflective', 'transmissive'});

    assert(isstruct(mesh) && all(isfield(mesh, {'p', 't', 'tc', 'b'})), ...
        'Expected mesh.p, mesh.t, mesh.tc, mesh.b from construct_mesh.');
    assert(isstruct(ref) && all(isfield(ref, {'L', 'S_0', 'r_0'})), ...
        'Expected ref.L, ref.S_0, ref.r_0 in SI units.');
    assert(isscalar(mesh) && isscalar(ref), 'mesh and ref must be scalar structures.');
    assert(isnumeric(mesh.p) && isnumeric(mesh.t) && isnumeric(mesh.b) && ...
        isnumeric(mesh.tc), 'Mesh geometry and connectivity must be numeric.');
    for key = {'L', 'S_0', 'r_0'}
        validateattributes(ref.(key{1}), {'numeric'}, ...
            {'real', 'finite', 'scalar', 'positive'});
    end

    P = double(mesh.p);
    t = double(mesh.t);
    b = double(mesh.b);
    rc = double(mesh.tc);
    assert(size(P, 1) == 2 && isreal(P) && all(isfinite(P(:))), ...
        'mesh.p must be finite 2 x N.');

    % The first nw coordinates are membrane nodal displacements; the remaining
    % 2*(n+1) coordinates are boom slopes and receive no direct membrane load.
    nw = size(P, 2);
    n = sqrt(nw) - 1;
    ne = size(t, 2);
    assert(n >= 2 && n == round(n) && mod(n, 2) == 0 && ne == 2 * n ^ 2, ...
        'Expected even-n square mesh with (n+1)^2 nodes and 2*n^2 triangles.');
    nq = nw + 2 * (n + 1);
    assert(size(t, 1) == 3 && isreal(t) && ...
        all(t(:) >= 1 & t(:) <= nw & t(:) == floor(t(:))), ...
        'Invalid triangle connectivity.');
    assert(isequal(size(b), [4, 2*n]) && isreal(b) && ...
        all(b(:) >= 1 & b(:) <= nq & b(:) == floor(b(:))) && ...
        all(b([1, 3], :) <= nw, 'all') && ...
        all(b([2, 4], :) > nw, 'all'), 'Invalid beam coordinate ordering.');
    assert(isequal(size(rc), [3, ne]) && isreal(rc) && ...
        all(isfinite(rc(:))), 'Invalid mesh.tc.');

    %% 2. Reference geometry and shape-function gradients

    % Each column contains the three vertex coordinates of one triangle.
    % Use the signed determinant for gradients and its magnitude for area.
    x = reshape(P(1, t(:)), 3, ne);
    y = reshape(P(2, t(:)), 3, ne);
    detJ = (x(2, :) - x(1, :)) .* (y(3, :) - y(1, :)) - ...
        (x(3, :) - x(1, :)) .* (y(2, :) - y(1, :));
    A0 = abs(detJ) / 2;
    assert(all(isfinite(A0) & A0 > 0), 'Degenerate triangle.');
    assert(max(abs(A0 - (ref.L / n) ^ 2 / 2)) <= 1e-10 * (ref.L / n) ^ 2, ...
        'Unexpected reference element area.');
    rcExpected = [mean(x, 1); mean(y, 1); zeros(1, ne)];
    assert(max(abs(rc(:) - rcExpected(:))) <= 1e-10 * ref.L, ...
        'mesh.tc inconsistent with mesh.p and mesh.t.');

    % Derivatives of the three linear barycentric shape functions.
    Bx = [y(2, :) - y(3, :); y(3, :) - y(1, :); ...
        y(1, :) - y(2, :)] ./ detJ;
    By = [x(3, :) - x(2, :); x(1, :) - x(3, :); ...
        x(2, :) - x(1, :)] ./ detJ;

    %% 3. Constant sparse finite element operators

    % Gx*q, Gy*q: element displacement gradients; W*q: centroid displacement.
    % H*f_z: integrated nodal force, since each linear shape function has
    % integral A0/3. Unloaded beam-slope rows of H are identically zero.
    I = repmat(1:ne, 3, 1);
    Gx = sparse(I(:), t(:), Bx(:), ne, nq);
    Gy = sparse(I(:), t(:), By(:), ne, nq);
    W = sparse(I(:), t(:), ones(3 * ne, 1) / 3, ne, nq);
    H = W.' * spdiags(A0(:), 0, ne, ne);

    %% 4. Load the explicitly selected optical model

    if strcmp(mode, 'hermite')
        if ischar(fit) || isstring(fit)
            assert((ischar(fit) && isrow(fit)) || (isstring(fit) && isscalar(fit)), ...
                'Provide one Hermite MAT file path.');
            assert(isfile(fit), 'Hermite MAT file not found.');
            s = load(fit, 'fit');
            assert(isfield(s, 'fit'), 'MAT file must contain fit.');
            fit = s.fit;
        end
        local_validate_fit(fit);
    else
        assert(isempty(fit), 'Analytical optical modes require fit=[] explicitly.');
    end

    % Preserve the v1 data schema and field names for existing callers.
    optical = struct('schema', 'diffractive_srp_v1', 'mode', mode, ...
        'n', n, 'nw', nw, 'nq', nq, 'ne', ne, 'rc', rc, 'A0', A0, ...
        'Gx', Gx, 'Gy', Gy, 'W', W, 'H', H, 'fit', fit, ...
        'S0', double(ref.S_0), 'rho0', double(ref.r_0), 'c', 299792458);
end

function local_validate_fit(fit)
% Reject incompatible frames/normalizations rather than silently converting
% them. Geometry and wavelength are not restricted to the NNA grating.
    required = {'schema', 'method', 'frame', 'doCosScale', 'phiPeriodic', ...
        'coordTheta', 'thetaDeg', 'phiDeg', 'uTheta', ...
        'surface_p', 'surface_o', 'surface_n'};
    assert(isstruct(fit) && isscalar(fit) && all(isfield(fit, required)), ...
        'Expected full v1 material-frame Hermite fit.');
    assert(strcmp(fit.schema, 'material_force_hermite_v1') && ...
        strcmp(fit.method, 'bicubic-hermite') && ...
        strcmp(fit.frame, 'grating_dynamics_p_o_n') && ...
        isequal(fit.doCosScale, true) && isequal(fit.phiPeriodic, false), ...
        'Incompatible Hermite schema, frame, normalization or periodicity.');
    assert(strcmp(fit.coordTheta, 'sin'), ...
        'Expected sin(theta) interpolation coordinate.');

    th = fit.thetaDeg(:);
    ph = fit.phiDeg(:);
    u = fit.uTheta(:);
    assert(numel(th) >= 2 && numel(ph) >= 2 && isreal(th) && ...
        isreal(ph) && all(isfinite([th; ph; u])) && ...
        all(diff(th) > 0) && all(diff(ph) > 0) && ...
        numel(u) == numel(th) && max(abs(u - sind(th))) <= 1e-12 && ...
        all(abs(th) < 90) && all(abs(ph) <= 90) && any(th == 0) && ...
        th(1) < 0 && th(end) > 0 && ph(1) == -90 && ph(end) == 90, ...
        'Expected signed front-face theta grid including zero and full [-90,90] phi chart.');

    for name = {'surface_p', 'surface_o', 'surface_n'}
        s = fit.(name{1});
        assert(all(isfield(s, {'coeff', 'thetaDeg', 'phiDeg', ...
            'uTheta', 'coordTheta'})) && ...
            isequal(s.thetaDeg(:), th) && isequal(s.phiDeg(:), ph) && ...
            isequal(s.uTheta(:), u) && strcmp(s.coordTheta, 'sin'), ...
            'Inconsistent component surface metadata.');
        C = s.coeff;
        assert(isa(C, 'double') && isreal(C) && ...
            size(C, 1) == 4 && size(C, 2) == 4 && ...
            size(C, 3) == numel(th) - 1 && size(C, 4) == numel(ph) - 1 && ...
            numel(C) == 16 * (numel(th) - 1) * (numel(ph) - 1), ...
            'Invalid Hermite coefficient dimensions.');

        % Validate in slabs to bound temporary memory for dense HQ fits.
        for j = 1:64:size(C, 4)
            assert(all(isfinite(C(:, :, :, j:min(j + 63, size(C, 4)))), 'all'), ...
                'Nonfinite Hermite coefficients.');
        end
    end
end
