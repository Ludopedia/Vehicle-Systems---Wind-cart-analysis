function [dX, data] = equations_of_motion(vehicle_param, inputs, X)
% 3-DOF planar wind-cart equations of motion (stateless, fsolve-compatible).
% State vector: X = [x; y; psi; u; v; r]

psi = X(3);
u   = X(4);
v   = X(5);
r   = X(6);

delta_s  = inputs.delta_s;   % [rad]
delta_t  = inputs.delta_t;   % [rad]
v_tw     = inputs.v_tw;      % [m/s]
alpha_tw = inputs.alpha_tw; % [rad]

p  = vehicle_param;
h  = p.h;
g  = p.g;
a  = p.a;
b  = p.b;
tr = p.tr;

% Default mast/CoE offsets if not yet added to vehicle_param
if isfield(p, 'xm'),  xm  = p.xm;  else, xm  = 0; end
if isfield(p, 'xsm'), xsm = p.xsm; else, xsm = 0; end

% 1. Sail aerodynamics & CoE position in body frame
xs = xm - xsm * cos(delta_s);
ys = -xsm * sin(delta_s);

v_aw_x = -v_tw * cos(alpha_tw - psi) - u - r * ys;
v_aw_y = -v_tw * sin(alpha_tw - psi) - v - r * xs;
v_aw   = hypot(v_aw_x, v_aw_y);

beta     = atan2(v, u);
alpha_aw = atan2(-v_aw_y, -v_aw_x) - beta;
alpha_s  = atan2(sin((alpha_aw + beta) - delta_s), cos((alpha_aw + beta) - delta_s));

%[CL, CD] = naca0012_aero(alpha_s);
CL=0.4;CD=0.015;
FL = 0.5 * p.rho_air * v_aw^2 * CL * p.A_v;
FD = 0.5 * p.rho_air * v_aw^2 * CD * p.A_v;

Fx_s = FL * sin(alpha_aw + beta) - FD * cos(alpha_aw + beta);
Fy_s = FL * cos(alpha_aw + beta) + FD * sin(alpha_aw + beta);

% 2. Parasitic fuselage + wheel drag R
n_f  = u / p.r_w;
n_rr = (u + 0.5 * tr * r) / p.r_w;
n_rl = (u - 0.5 * tr * r) / p.r_w;

F_DB = -0.5 * p.rho_air * v_aw_x^2 * p.C_DB * p.A_B;
F_DW = -p.C_W * (abs(n_f) + abs(n_rr) + abs(n_rl));
R    = F_DB + F_DW;

% 3. Quasi-steady normal loads (steady-state lateral acceleration a_y = r*u)
a_y_load = r * u;

Fn_f_raw = (b * p.M * g - (h + p.h_r) * Fx_s - h * R) / p.L;
Fn_r     = (a * p.M * g + (h + p.h_r) * Fx_s + h * R) / p.L;

delta_Fz  = (p.M * a_y_load * h - Fy_s * (h + p.h_r)) / tr;
Fn_rr_raw = Fn_r / 2 - delta_Fz;
Fn_rl_raw = Fn_r / 2 + delta_Fz;

% 4. Clamp normal loads for Dugoff numerical safety
Fn_f  = max(Fn_f_raw,  1e-3);
Fn_rr = max(Fn_rr_raw, 1e-3);
Fn_rl = max(Fn_rl_raw, 1e-3);

% 5. Wheel slip angles
u_safe   = sign(u + (u == 0)) * max(abs(u), 0.1);
u_rr_eff = max(abs(u + 0.5*tr*r), 0.1) * sign(u + 0.5*tr*r + ((u + 0.5*tr*r) == 0));
u_rl_eff = max(abs(u - 0.5*tr*r), 0.1) * sign(u - 0.5*tr*r + ((u - 0.5*tr*r) == 0));

alpha_f  = atan2(v + r*a, u_safe)   - delta_t;
alpha_rr = atan2(v - r*b, u_rr_eff);
alpha_rl = atan2(v - r*b, u_rl_eff);

% 6. Longitudinal force: paper Eq. (12), load-proportional rolling resistance
%    (identical for both tyre models so the comparison is not confounded)
Fx_f  = -p.mu_r * Fn_f;
Fx_rr = -p.mu_r * Fn_rr;
Fx_rl = -p.mu_r * Fn_rl;

% 7. Lateral force: linear OR Dugoff, s = 0 in both cases
switch p.tyre_model
    case 'linear'
        Fy_f  = -p.Ca_f * alpha_f;
        Fy_rr = -p.Ca_r * alpha_rr;
        Fy_rl = -p.Ca_r * alpha_rl;
    case 'dugoff'
        Fy_f  = tyre_model_Dugoff(Fn_f,  alpha_f,  0, p.mu, p.Cx, p.Ca_f, 0); Fy_f  = Fy_f(2);
        Fy_rr = tyre_model_Dugoff(Fn_rr, alpha_rr, 0, p.mu, p.Cx, p.Ca_r, 0); Fy_rr = Fy_rr(2);
        Fy_rl = tyre_model_Dugoff(Fn_rl, alpha_rl, 0, p.mu, p.Cx, p.Ca_r, 0); Fy_rl = Fy_rl(2);
    otherwise
        error('Unknown tyre_model: %s', p.tyre_model);
end

% 8. Rotate front-wheel force into body frame; rears are already in body frame
Fx_f_body = Fx_f*cos(delta_t) - Fy_f*sin(delta_t);
Fy_f_body = Fx_f*sin(delta_t) + Fy_f*cos(delta_t);

Fx_rr_body = Fx_rr;  Fy_rr_body = Fy_rr;
Fx_rl_body = Fx_rl;  Fy_rl_body = Fy_rl;

% 9. Sum body forces & yaw moment
Fx_tot = Fx_f_body + Fx_rr_body + Fx_rl_body + Fx_s + R ;%+ Fx_roll;
Fy_tot = Fy_f_body + Fy_rr_body + Fy_rl_body + Fy_s;
Mz_tot = -Fx_s * ys + Fy_s * xs ...
         + a * Fy_f_body - b * (Fy_rr_body + Fy_rl_body) ...
         - 0.5 * tr * (Fx_rr_body - Fx_rl_body);

% 10. State derivatives: [x_dot; y_dot; psi_dot; u_dot; v_dot; r_dot]
dX = zeros(6, 1);
dX(1) = u * cos(psi) - v * sin(psi);
dX(2) = u * sin(psi) + v * cos(psi);
dX(3) = r;
dX(4) = Fx_tot / p.M + r * v;
dX(5) = Fy_tot / p.M - r * u;
dX(6) = Mz_tot / p.Izz;

% 11. Optional diagnostics
if nargout > 1
    data.Fn_raw      = [Fn_f_raw; Fn_rr_raw; Fn_rl_raw];
    data.rolled_over = any(data.Fn_raw <= 0);
    data.alpha       = [alpha_f; alpha_rr; alpha_rl];
    data.F_sail      = [Fx_s; Fy_s; -Fx_s * ys + Fy_s * xs];
    data.F_tyre_body = [Fx_f_body + Fx_rr_body + Fx_rl_body; ...
                        Fy_f_body + Fy_rr_body + Fy_rl_body];
end
end