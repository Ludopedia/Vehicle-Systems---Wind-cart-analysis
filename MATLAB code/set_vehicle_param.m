function vehicle_param = set_vehicle_param()
%
% This function is for defining the vehicle parameters in a structure
% 'vehicle_param'. 
%

% Set number of degrees-of-freedom for the model:
vehicle_param.n_dofs = 3;

% basic data
vehicle_param.g = 9.81; %[m/s²]

% Define additional system parameters:
vehicle_param.M = 1500; % vehicle mass [kg]
vehicle_param.Izz = 2058; % vehicle moment of inertia [kgm²]
vehicle_param.L = 3.18; % Wheel base [m]
vehicle_param.h = 0.5;  % cog heigth wrt wheel axle [m]
vehicle_param.a = 1.531;  % Distance between front axle and cog [m]
vehicle_param.b = vehicle_param.L-vehicle_param.a;

% Aerodynamic data
vehicle_param.h_r = 0.4; % height of CoE relative to CoM [m]
vehicle_param.C_DB = 0.3; % Body aerodynamics drag coefficient [Ns²/(m.kg)]
vehicle_param.C_W = 0.02; % wheel drag
vehicle_param.A_v = 1.9; % sail surface area [m²]
vehicle_param.A_B = 1; %body surface area
vehicle_param.rho_air = 1.3; % density of air [kg/m³]

% Tyre data
vehicle_param.r_w = 0.3; % wheel radius [m]
vehicle_param.Cx = 1.3e5; % longitudinal tyre-stiffness wheels
vehicle_param.Cy= 3e4; % lateral tyre-stiffness wheels
vehicle_param.mu = 1; % friction constant between wheel-road [/]
vehicle_param.mu_r = 0.1; % total rolling friction coef

% Vehicle data
vehicle_param.tr = 1.8; % Track width of the rear axle [m]

end