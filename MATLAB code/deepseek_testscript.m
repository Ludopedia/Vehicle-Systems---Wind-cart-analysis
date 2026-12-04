% paper_comparison.m — reproduce Reina & Foglia (2019) Section 3.1
% Uses only Table 1 parameters. No dependence on set_vehicle_param.m.
% Requires: equations_of_motion.m (fixed), naca0012_aero.m, windcart_steady_residual.m

clear; clc;

% ---- Table 1 parameters ----
p = struct();
p.g     = 9.81;
p.M     = 100;   p.Izz = 30;
p.a     = 1.05;  p.b  = 0.60;  p.L = 1.65;
p.tr    = 1.40;
p.h     = 0.30;  p.h_r = 1.70;
p.A_v   = 2.0;   p.A_B = 0.25;
p.C_DB  = 0.473; p.C_W = 0.0216;
p.rho_air = 1.225;
p.r_w   = 0.175;                    % code has single r_w; rear tyre drives R term
p.mu_r  = 0.0;                      % see §5
p.mu    = 1.0;
p.Cx    = 1.3e5;

% Cornering stiffness: see §4. Start with the Fig-11-consistent values,
% then re-run with the Table-1-print values to expose the discrepancy.
p.Ca_f  = 80;    p.Ca_r  = 160;     % Fig 11-consistent
% p.Ca_f = 800;  p.Ca_r  = 1600;    % Table-1-print (sanity check)

% CoE at CoG (base case of Section 3.1, l_w = 0)
p.xm    = 0;     p.xsm   = 0;

% ---- Scenario from Section 3.1 ----
env = struct();
env.v_tw    = 5.0;
env.phi     = 60*pi/180;
env.delta_s = 5*pi/180;
env.delta_t = 0;

% ---- Solve both models ----
opts = optimoptions('fsolve','Display','off', ...
    'TolFun',1e-10,'TolX',1e-10,'Algorithm','levenberg-marquardt');
z0   = [10; 0; 0];  % [u; v; r]

p.tyre_model = 'linear';
[zL,~,eL] = fsolve(@(z) windcart_steady_residual(z,p,env,'fixed_steer'), z0, opts);

p.tyre_model = 'dugoff';
[zD,~,eD] = fsolve(@(z) windcart_steady_residual(z,p,env,'fixed_steer'), z0, opts);

% ---- Diagnostics ----
p.tyre_model = 'linear';
[~, dL] = windcart_steady_residual(zL, p, env, 'fixed_steer');

V     = hypot(zL(1), zL(2));
beta  = atan2(zL(2), zL(1));

% Recover alpha_aw and alpha_s the same way equations_of_motion does
psi = 0; alpha_tw = env.phi + beta;        % consistent with windcart_steady_residual
v_aw_x = -env.v_tw*cos(alpha_tw - psi) - zL(1);
v_aw_y = -env.v_tw*sin(alpha_tw - psi) - zL(2);
v_aw   = hypot(v_aw_x, v_aw_y);
alpha_aw = atan2(-v_aw_y, -v_aw_x) - beta;
alpha_s  = alpha_aw + beta - env.delta_s;
% [CL, CD] = naca0012_aero(alpha_s*180/pi);
% L  = 0.5*p.rho_air*v_aw^2*CL*p.A_v;
% D  = 0.5*p.rho_air*v_aw^2*CD*p.A_v;

% ---- Print paper's targets next to simulation ----
fprintf('\nSection 3.1 verification (v_tw=5, phi=60, ds=5, dt=0):\n');
fprintf('  %-10s %10s %10s   %-10s %10s %10s\n', ...
    'quantity','paper','linear','quantity','paper','linear');
fprintf('  %-10s %10.2f %10.2f   %-10s %10.2f %10.2f\n', ...
    'V [m/s]',15.7,V,     'beta [°]',-0.8,beta*180/pi);
fprintf('  %-10s %10.2f %10.2f   %-10s %10.2f %10.2f\n', ...
    'a_aw [°]',9.3,alpha_aw*180/pi,  'a_s [°]',3.5,alpha_s*180/pi);
% fprintf('  %-10s %10.2f %10.2f   %-10s %10.2f %10.2f\n', ...
%     'L [N]',220,L,   'D [N]',4.8,D);
% fprintf('  %-10s %10.2f %10.2f\n','dFzr [N]',386.5,  ...
%     (p.M*zL(1)*zL(3)*p.h - L*sin(alpha_aw+beta)*(p.h+p.h_r))/p.tr);

% ---- Linear vs Dugoff ----
fprintf('\nLinear vs Dugoff (same inputs):\n');
fprintf('  linear: u=%.4f  v=%.4f  r=%.6f\n', zL);
fprintf('  dugoff: u=%.4f  v=%.4f  r=%.6f\n', zD);
fprintf('  delta : du=%.2e  dv=%.2e  dr=%.2e\n', zD-zL);
fprintf('  exit  : linear=%d, dugoff=%d\n', eL, eD);

if max(abs(zD - zL)) < 1e-6
    fprintf('\n  ✓ Linear == Dugoff to 1e-6 — confirms linear regime (as expected in S3.1).\n');
    
end

