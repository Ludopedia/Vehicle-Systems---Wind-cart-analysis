function [dX, data] = equations_of_motion(vehicle_param, inputs, X)
% 3-DOF planar wind-cart equations of motion (ISO body frame: +x fwd, +y left, +z up).
% Stateless, fsolve-compatible.
% State vector: X = [x; y; psi; u; v; r]

psi = X(3);
u   = X(4);
v   = X(5);
r   = X(6);

delta_s  = inputs.delta_s;   % [rad]
delta_t  = inputs.delta_t;   % [rad]
v_tw     = inputs.v_tw;      % [m/s]
alpha_tw = inputs.alpha_tw;  % [rad]

p  = vehicle_param;
h  = p.h;
g  = p.g;
a  = p.a;
b  = p.b;
tr = p.tr;

% Default mast/CoE offsets and front/rear wheel radii if not set
if isfield(p, 'xm'),        xm   = p.xm;        else, xm   = 0;     end
if isfield(p, 'xsm'),       xsm  = p.xsm;       else, xsm  = 0;     end
if isfield(p, 'r_w_front'), r_wf = p.r_w_front; else, r_wf = p.r_w; end
if isfield(p, 'r_w_rear'),  r_wr = p.r_w_rear;  else, r_wr = p.r_w; end

% Optional CoE height override (default: h + h_r per Fig. 5 & Eq. 20)
if isfield(p, 'CoE_height')
    z_CoE = p.CoE_height;
else
    z_CoE = h + p.h_r;
end

% 1. Sail aerodynamics & CoE position in ISO body frame
xs = xm - xsm * cos(delta_s);
ys = -xsm * sin(delta_s);

% Eq. (4): v_aw = v_tw^V - V - [0;0;r] x [xs;ys;zs] -> +r*ys on x, -r*xs on y
v_aw_x = -v_tw * cos(alpha_tw - psi) - u + r * ys;
v_aw_y = -v_tw * sin(alpha_tw - psi) - v - r * xs;
v_aw   = hypot(v_aw_x, v_aw_y);

beta     = atan2(v, u);
gamma_aw = atan2(-v_aw_y, -v_aw_x);   % = alpha_aw + beta
alpha_aw = gamma_aw - beta;
alpha_s  = atan2(sin(gamma_aw - delta_s), cos(gamma_aw - delta_s));

[CL, CD] = NACA(alpha_s);
FL = 0.5 * p.rho_air * v_aw^2 * CL * p.A_v;
FD = 0.5 * p.rho_air * v_aw^2 * CD * p.A_v;

% Corrected Eq. (18): wind from port (gamma_aw > 0, alpha_s > 0) pushes to starboard (-y)
Fx_s =   FL * sin(gamma_aw) - FD * cos(gamma_aw);
Fy_s = -(FL * cos(gamma_aw) + FD * sin(gamma_aw));

% 2. Parasitic fuselage + wheel drag R (Eq. 19)
% In ISO (+y left, r > 0 CCW): right wheel (y = -tr/2) moves at u + 0.5*tr*r,
%                              left  wheel (y = +tr/2) moves at u - 0.5*tr*r.
omega_f  = u / r_wf;
omega_rr = (u + 0.5 * tr * r) / r_wr;
omega_rl = (u - 0.5 * tr * r) / r_wr;

if isfield(p, 'wheel_speed_unit') && strcmpi(p.wheel_speed_unit, 'rev_s')
    unit_scale = 1 / (2 * pi);
else
    unit_scale = 1.0; % default: rad/s
end
n_f  = omega_f  * unit_scale;
n_rr = omega_rr * unit_scale;
n_rl = omega_rl * unit_scale;

F_DB = -0.5 * p.rho_air * v_aw_x^2 * p.C_DB * p.A_B;
F_DW = -p.C_W * (abs(n_f) + abs(n_rr) + abs(n_rl));
R    = F_DB + F_DW;

% 3. Quasi-steady normal loads (paper p. 704-705 & Eq. 20 in ISO frame)
a_y_load = r * u;

% Forward sail thrust Fx_s > 0 pitches nose down -> loads front wheel (+), unloads rear (-)
Fn_f_raw = (b * p.M * g + z_CoE * Fx_s + h * R) / p.L;
Fn_r     = (a * p.M * g - z_CoE * Fx_s - h * R) / p.L;

% Eq. (20): Fy_s < 0 (starboard push) or a_y_load > 0 (left turn) -> delta_Fz > 0
% Loads outer/starboard wheel (rr: +delta_Fz) and unloads inner/port wheel (rl: -delta_Fz)
delta_Fz  = (p.M * a_y_load * h - Fy_s * z_CoE) / tr;
Fn_rr_raw = Fn_r / 2 + delta_Fz;
Fn_rl_raw = Fn_r / 2 - delta_Fz;

% 4. Clamp normal loads for Dugoff numerical safety
Fn_f  = max(Fn_f_raw,  1e-3);
Fn_rr = max(Fn_rr_raw, 1e-3);
Fn_rl = max(Fn_rl_raw, 1e-3);

% 5. Wheel slip angles (Eq. 1-3)
u_safe   = sign(u + (u == 0)) * max(abs(u), 0.1);
u_rr_val = u + 0.5 * tr * r;
u_rl_val = u - 0.5 * tr * r;
u_rr_eff = sign(u_rr_val + (u_rr_val == 0)) * max(abs(u_rr_val), 0.1);
u_rl_eff = sign(u_rl_val + (u_rl_val == 0)) * max(abs(u_rl_val), 0.1);

alpha_f  = atan2(v + r * a, u_safe)   - delta_t;
alpha_rr = atan2(v - r * b, u_rr_eff);
alpha_rl = atan2(v - r * b, u_rl_eff);

% 6. Longitudinal tyre force: Eq. (12), load-proportional rolling resistance
Fx_f  = -p.mu_r * Fn_f;
Fx_rr = -p.mu_r * Fn_rr;
Fx_rl = -p.mu_r * Fn_rl;

% 7. Lateral tyre force: linear OR Dugoff, s = 0 in both cases
switch lower(p.tyre_model)
    case 'linear'
        Fy_f  = -p.Ca_f * alpha_f;
        Fy_rr = -p.Ca_r * alpha_rr;
        Fy_rl = -p.Ca_r * alpha_rl;
    case 'dugoff'
        F_tmp = tyre_model_Dugoff(Fn_f,  alpha_f,  0, p.mu, p.Cx, p.Ca_f, 0); Fy_f  = F_tmp(2);
        F_tmp = tyre_model_Dugoff(Fn_rr, alpha_rr, 0, p.mu, p.Cx, p.Ca_r, 0); Fy_rr = F_tmp(2);
        F_tmp = tyre_model_Dugoff(Fn_rl, alpha_rl, 0, p.mu, p.Cx, p.Ca_r, 0); Fy_rl = F_tmp(2);
    otherwise
        error('Unknown tyre_model: %s', p.tyre_model);
end

% 8. Rotate front-wheel force into body frame; rears are already in body frame (Eq. 13)
Fx_f_body = Fx_f * cos(delta_t) - Fy_f * sin(delta_t);
Fy_f_body = Fx_f * sin(delta_t) + Fy_f * cos(delta_t);

Fx_rr_body = Fx_rr;  Fy_rr_body = Fy_rr;
Fx_rl_body = Fx_rl;  Fy_rl_body = Fy_rl;

% 9. Sum body forces & yaw moment (ISO: rr at y = -tr/2, rl at y = +tr/2)
Mz_sail = -Fx_s * ys + Fy_s * xs;
Fx_tot  = Fx_f_body + Fx_rr_body + Fx_rl_body + Fx_s + R;
Fy_tot  = Fy_f_body + Fy_rr_body + Fy_rl_body + Fy_s;
Mz_tot  = Mz_sail ...
          + a * Fy_f_body - b * (Fy_rr_body + Fy_rl_body) ...
          + 0.5 * tr * (Fx_rr_body - Fx_rl_body);

% 10. State derivatives: [x_dot; y_dot; psi_dot; u_dot; v_dot; r_dot]
dX    = zeros(6, 1);
dX(1) = u * cos(psi) - v * sin(psi);
dX(2) = u * sin(psi) + v * cos(psi);
dX(3) = r;
dX(4) = Fx_tot / p.M + r * v;
dX(5) = Fy_tot / p.M - r * u;
dX(6) = Mz_tot / p.Izz;

% 11. Optional diagnostics
if nargout > 1
    data.Fn_raw      = [Fn_f_raw; Fn_rr_raw; Fn_rl_raw];
    data.delta_Fz    = delta_Fz;
    data.rolled_over = any(data.Fn_raw <= 0);
    data.alpha       = [alpha_f; alpha_rr; alpha_rl];
    data.alpha_aw    = alpha_aw;
    data.alpha_s     = alpha_s;
    data.v_aw        = v_aw;
    data.L_D         = [FL; FD];
    data.R_parts     = [F_DB; F_DW; R];
    data.F_sail      = [Fx_s; Fy_s; Mz_sail];
    data.F_tyre_body = [Fx_f_body + Fx_rr_body + Fx_rl_body; ...
                        Fy_f_body + Fy_rr_body + Fy_rl_body];
end
end