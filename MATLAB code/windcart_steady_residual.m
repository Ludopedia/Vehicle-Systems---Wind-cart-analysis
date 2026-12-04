function [res, info] = windcart_steady_residual(z_unknown, vehicle_param, env_input, mode)
% WINDCART_STEADY_RESIDUAL Thin fsolve wrapper around equations_of_motion_3w.
%
% Assumes state vector X = [x; y; psi; u; v; r] (body velocities in indices 4:6).
% If equations_of_motion_3w includes wheel spin states, append their free-rolling
% speeds to X below.
%
% MODES:
%   'fixed_steer'         : z_unknown = [u; v; r]       (uses env_input.delta_t)
%   'trim_steer_straight' : z_unknown = [u; v; delta_t] (enforces r = 0)

if nargin < 4 || isempty(mode)
    mode = 'fixed_steer';
end

switch mode
    case 'fixed_steer'
        u = z_unknown(1);
        v = z_unknown(2);
        r = z_unknown(3);
        delta_t = env_input.delta_t;
    case 'trim_steer_straight'
        u = z_unknown(1);
        v = z_unknown(2);
        r = 0.0;
        delta_t = z_unknown(3);
    otherwise
        error('Unknown mode: %s', mode);
end

% Build state vector at arbitrary inertial position/heading (x = y = psi = 0)
X = [0; 0; 0; u; v; r];

% Map course-relative wind angle phi to inertial wind direction at psi = 0
beta = atan2(v, u);

inputs.delta_t  = delta_t;
inputs.delta_s  = env_input.delta_s;
inputs.v_tw     = env_input.v_tw;
inputs.alpha_tw = env_input.phi + beta;

% Evaluate physics in one place
if nargout > 1
    [dX, info] = equations_of_motion(vehicle_param, inputs,X);
else
    dX = equations_of_motion(vehicle_param, inputs, X);
end

% Steady-state equilibrium: du/dt = 0, dv/dt = 0, dr/dt = 0
res = dX(4:6);
end