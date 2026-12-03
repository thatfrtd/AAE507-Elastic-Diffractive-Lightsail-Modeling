%%%
% Create reference problem parameters struct
%%%
ref.L = 100; % [m] Sail side length
ref.L_b = ref.L * sqrt(2); % [m] Beam length
ref.t_m = 2.5*1e-6; % [m] Membrane thickness
ref.sigma_m = 1660; % [kg / m3] Membrane density
ref.t_b = 0.1e-3; % [m] Boom wall thickness
ref.r_b = 3.5e-2; % [m] Boom radius
ref.sigma_b = 1660; % [kg / m3] Boom density
ref.E_b = 68.95e9; % [Pa] Boom Young's modulus
ref.m_p = 20; % [kg] Payload mass
ref.r_p = [0; 0; -0.1]; % [m] Payload position
ref.l = 5; % [m] Control vane side length
ref.m_c = 0.3124; % [kg] Control vane mass
ref.zeta = 0.005; % [] Structural damping factor
ref.T = 0.0172; % [N / m] Sail surface tension

ref.r_c = [-1, 1, 1, -1;
           -1, 1, -1, 1;
           0, 0, 0, 0] * ref.L / 2;
ref.uc_alpha = deg2rad([225; 45; 315; 135]);

ref.S_0 = 1368; % [N / m2] Solar radiation flux
ref.r_0 = 1.496e11; % [m] Reference solar distance (1 AU) 

ref.n_w_bc_dof_elim = 1;
ref.n_phi_bc_dof_elim = 2;

ref.nx = @(n) 2 * (6 + (n + 1) ^ 2 + 2 * (n + 1));
ref.nu = 8;

save reference_prob_data ref