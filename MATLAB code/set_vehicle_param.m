function vehicle_param = set_vehicle_param()
%
% This function is for defining the vehicle parameters in a structure
% 'vehicle_param'. 
%

% Set number of degrees-of-freedom for the model:
vehicle_param.n_dofs = 3; % X, Y and yaw

% basic data
vehicle_param.g = 9.81; %[m/s²]

% Define additional system parameters:
vehicle_param.M = 100; % vehicle mass [kg]
vehicle_param.Izz = 30; % vehicle moment of inertia [kgm²]

vehicle_param.rear_width = 1.4; % Wheel base [m]
vehicle_param.L = 1.65;  % cog heigth wrt wheel axle [m]
vehicle_param.a = 1.05;  % Distance between front axle and cog [m]
vehicle_param.b = vehicle_param.L-vehicle_param.a;

% Aerodynamic data
vehicle_param.CoE_height = 1.7; % height of CoE [m]
vehicle_param.CoM_height = 0.3; % height of CoE [m]
vehicle_param.h_r = vehicle_param.CoE_height - vehicle_param.CoM_height; % height of CoE relative to CoM [m]

vehicle_param.C_DB = 0.473; % Body aerodynamics drag coefficient [Ns²/(m.kg)]
vehicle_param.C_W = 0.0216; % wheel drag [Ns]
vehicle_param.A_v = 2; % sail surface area [m²]
vehicle_param.A_B = 0.25; %body surface area
vehicle_param.rho_air = 1.3; % density of air [kg/m³]

% Tyre data
vehicle_param.r_w_front = 0.25; % wheel radius [m]
vehicle_param.r_w_rear = 0.35; % wheel radius [m]
vehicle_param.Cx = 160*180/3.14; % longitudinal tyre-stiffness wheels
vehicle_param.Cy= 160*180/3.14; % lateral tyre-stiffness wheels [N/m]
vehicle_param.Cy= 160*180/3.14; % lateral tyre-stiffness wheels [N/m]
vehicle_param.mu = 0.75; % friction constant between wheel-road [/]

vehicle_param.mu_r = 0.1; % total rolling friction coef

% Vehicle data
vehicle_param.tr = 1.8; % Track width of the rear axle [m]

end