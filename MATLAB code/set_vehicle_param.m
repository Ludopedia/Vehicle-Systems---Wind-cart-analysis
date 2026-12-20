function vehicle_param = set_vehicle_param()
% Paper: Reina & Foglia (2019), Table 1.
% Corrections documented in the paper: see text on cornering stiffness,
% h_r convention, and mu_r = 0 for the Section 3.1 benchmark.

vehicle_param.g   = 9.81;
vehicle_param.n_dofs = 3;

% Mass & inertia
vehicle_param.M   = 100;    % [kg]
vehicle_param.Izz = 30;     % [kg·m²]

% Geometry (Table 1)
vehicle_param.L   = 1.65;   % wheelbase [m]
vehicle_param.a   = 1.05;   % CoG  front axle [m]
vehicle_param.b   = vehicle_param.L - vehicle_param.a;
vehicle_param.tr  = 1.40;   % rear track [m]      (was 1.8 — fixed)

% Heights (Table 1)
vehicle_param.h     = 0.30;               % CoG height [m]  (was missing)
vehicle_param.h_r   = 1.70;               % CoE above ground [m]  (Table 1 literal)
vehicle_param.CoM_height = vehicle_param.h;
vehicle_param.CoE_height = vehicle_param.h + vehicle_param.h_r;  % [m]

% Aero (Table 1)
vehicle_param.C_DB  = 0.473;
vehicle_param.C_W   = 0.0216;
vehicle_param.A_v   = 2.0;
vehicle_param.A_B   = 0.25;
vehicle_param.rho_air = 1.225;

% Tyres — radii (Table 1 diameters /2)
vehicle_param.r_w_front = 0.125;   % D_A = 0.25 m   radius
vehicle_param.r_w_rear  = 0.175;   % D_P = 0.35 m   radius
vehicle_param.r_w       = vehicle_param.r_w_rear;  % fallback for existing code

% Tyres — stiffness  (see paper §4 for C justification)
vehicle_param.Ca_f = 3400;         % front cornering stiffness [N/rad]
vehicle_param.Ca_r = 3400;         % rear  cornering stiffness [N/rad]
vehicle_param.Cx   = 1.3e5;        % longitudinal stiffness [N] (unused at s=0)

% Friction & resistance
vehicle_param.mu   = 0.75;         % (asphalt; override per-surface in sweeps)
vehicle_param.mu_r = 0.0;          % paper benchmark implicit; use ~0.02 for asphalt

% Sail geometry (Table 1 chord c = 0.66 m; CoE offsets — paper §4)
vehicle_param.c    = 0.66;
vehicle_param.xm   = 0.0;          % mast offset; set non-zero for §4.1 tests
vehicle_param.xsm  = 0.0;          % CoE offset along chord

end