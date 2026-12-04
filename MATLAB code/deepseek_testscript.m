% paper_comparison.m — Section 3.1 verification + performance polar
%
% Three-sections:
%   A) Section 3.1 point comparison at three φ interpretations (60/40/120)
%   B) Performance polar (Fig. 8a reconstruction) — smooth δ_s sweep + warm-start
%   C) Diagnostic φ-sweep at fixed δ_s = 10° (paper's peak trim)
%
% Requires: set_vehicle_param.m, equations_of_motion.m, NACA.m,
%           tyre_model_Dugoff.m, windcart_steady_residual.m

clear; clc; close all;

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air = 1.225;    % Table 1's L=220N assumes this, not 1.3
p.Ca_r    = 3400;     % per-wheel; rear axle = 6800 N/rad (Fig 11-consistent)
                      % Ca_f = 3400 per wheel; single front wheel is already axle

opts = optimoptions('fsolve','Display','off', ...
    'TolFun',1e-10,'TolX',1e-10,'MaxIterations',200, ...
    'Algorithm','levenberg-marquardt');


%% ================= A) Section 3.1 point comparison =================
cases = {
    struct('name','phi =  60°  (code convention: course-relative)',   'phi_deg',  60, 'v_tw', 5)
    struct('name','phi =  40°  (paper-literal: matches paper alpha_aw)','phi_deg', 40, 'v_tw', 5)
    struct('name','phi = 120°  (60° from dead-upwind / close-hauled)', 'phi_deg',120, 'v_tw', 5)
};

delta_s_deg = 5;
delta_t_deg = 0;
z0_list = [5; 10; 15; 20; 25; 30];

for c = 1:numel(cases)
    tc  = cases{c};
    env = struct();
    env.v_tw    = tc.v_tw;
    env.phi     = tc.phi_deg * pi/180;
    env.delta_s = delta_s_deg * pi/180;
    env.delta_t = delta_t_deg * pi/180;

    fprintf('\n============================================================\n');
    fprintf('%s\n', tc.name);
    fprintf('  v_tw=%.1f m/s   phi=%.1f°   delta_s=%.1f°   delta_t=%.1f°\n', ...
        env.v_tw, tc.phi_deg, delta_s_deg, delta_t_deg);
    fprintf('============================================================\n');

    tic;
    [zL_fast, zL_all] = solve_multistart(p, env, opts, z0_list, 'linear');
    [zD_fast, zD_all] = solve_multistart(p, env, opts, z0_list, 'dugoff');
    fprintf('  (%d linear + %d dugoff equilibria in %.2f s)\n', ...
        size(zL_all,1), size(zD_all,1), toc);

    fprintf('\n  Linear model — all valid equilibria:\n');
    print_solutions(zL_all, env);

    fprintf('  Dugoff model — all valid equilibria:\n');
    print_solutions(zD_all, env);

    if isempty(zL_fast)
        fprintf('\n  WARNING: no valid linear equilibrium for this case.\n');
        continue;
    end

    fprintf('\n  --- Fastest linear equilibrium vs paper ---\n');
    report_against_paper(zL_fast, p, env);

    if ~isempty(zD_fast)
        fprintf('\n  --- Linear vs Dugoff (fastest valid) ---\n');
        fprintf('    linear: u=%9.4f   v=%9.4f   r=%12.6f\n', zL_fast);
        fprintf('    dugoff: u=%9.4f   v=%9.4f   r=%12.6f\n', zD_fast);
        fprintf('    delta : du=%.2e  dv=%.2e  dr=%.2e\n', zD_fast - zL_fast);
    end
end


%% ================= B) Performance polar (paper Fig. 8a) =================
fprintf('\n\n============================================================\n');
fprintf('B) Polar V_max(phi) — linear model, v_tw = 8 m/s\n');
fprintf('   Paper Fig. 8(a) target: peak ~ 31.6 m/s at phi ~ 132°\n');
fprintf('============================================================\n');

env_p = struct();
env_p.v_tw    = 8.0;
env_p.delta_t = 0;

phi_sweep = 20:10:170;
V_max_arr = nan(size(phi_sweep));
ds_arr    = nan(size(phi_sweep));

z_prev = [15; 0; 0];   % warm-start seed for the first phi

fprintf('\n  %4s   %10s   %10s   %s\n', 'phi', 'V_max[m/s]', 'delta_s[°]', 'status');
for k = 1:numel(phi_sweep)
    env_p.phi = phi_sweep(k) * pi/180;

    V_best = 0;  ds_best = NaN;  z_best = [];
    for ds_deg = -10:1:30
        env_p.delta_s = ds_deg * pi/180;

        % Warm-start from previous phi's winner, plus a mid-range fallback
        z0_k = [z_prev(1); 15];
        [zf, ~] = solve_multistart(p, env_p, opts, z0_k, 'linear');

        if ~isempty(zf)
            V = hypot(zf(1), zf(2));
            if V > V_best
                V_best  = V;
                ds_best = ds_deg;
                z_best  = zf;
            end
        end
    end

    if ~isempty(z_best)
        z_prev = z_best;                % warm-start next phi
        status = 'ok';
    else
        status = 'no solution';
    end
    V_max_arr(k) = V_best;
    ds_arr(k)    = ds_best;

    fprintf('  %4d   %10.2f   %10.2f   %s\n', ...
        phi_sweep(k), V_best, ds_best, status);
end

if any(isfinite(V_max_arr))
    [V_peak, ipk] = max(V_max_arr);
    fprintf('\n  Peak: V_max = %.2f m/s at phi = %d°  (paper: 31.6 at 132°)\n', ...
        V_peak, phi_sweep(ipk));
else
    fprintf('\n  No valid polar points found.\n');
end

figure('Color','w','Position',[100 100 720 520]);
subplot(2,1,1);
polarplot(phi_sweep(~isnan(V_max_arr))*pi/180, ...
          V_max_arr(~isnan(V_max_arr)), 'ko-', 'LineWidth',1.4, ...
          'MarkerFaceColor','k');
title(sprintf('V_{max}(\\phi), v_{tw}=8 m/s — paper peak %.1f m/s', 31.6));

subplot(2,1,2);
plot(phi_sweep, ds_arr, 'bo-', 'LineWidth',1.4, 'MarkerFaceColor','b');
xlabel('\phi [°]');  ylabel('\delta_s^{opt} [°]');
grid on;  xlim([0 180]);
title('Optimal sail trim vs \phi');


%% ================= C) Diagnostic φ-sweep at δ_s = 10° =================
fprintf('\n\n============================================================\n');
fprintf('C) Diagnostic: V(phi) at fixed delta_s = 10° (linear model)\n');
fprintf('   If peak lands near 132° → code convention matches paper.\n');
fprintf('   If peak lands near 48°  → paper φ = 180 − φ_code.\n');
fprintf('============================================================\n');

phi_fine = 0:10:180;
V_fine   = nan(size(phi_fine));
z_prev   = [15; 0; 0];

env_d = struct();
env_d.v_tw    = 8.0;
env_d.delta_t = 0;
env_d.delta_s = 10 * pi/180;

fprintf('\n  %4s   %10s\n', 'phi', 'V[m/s]');
for k = 1:numel(phi_fine)
    env_d.phi = phi_fine(k) * pi/180;
    [zf, ~] = solve_multistart(p, env_d, opts, [z_prev(1); 15; 25], 'linear');
    if ~isempty(zf)
        V_fine(k) = hypot(zf(1), zf(2));
        z_prev    = zf;
    end
    fprintf('  %4d   %10.2f\n', phi_fine(k), V_fine(k));
end

figure('Color','w','Position',[100 600 720 360]);
plot(phi_fine, V_fine, 'ks-', 'LineWidth',1.4, 'MarkerFaceColor','k');
xlabel('\phi [°]');  ylabel('V [m/s]');
grid on;  xlim([0 180]);
title('Diagnostic: V(\phi) at \delta_s = 10°, v_{tw}=8 m/s');


%% ================= Helper functions =================

function [z_fast, z_all] = solve_multistart(p, env, opts, z0_list, model)
% Multi-start fsolve with physical acceptance criteria.
%
% Accepts a solution only if:
%   - fsolve exitflag > 0
%   - residual norm(dX(4:6)) < 1e-6
%   - u > 0.5 m/s                 (forward motion)
%   - V < 8*v_tw + 5 m/s          (loose land-yacht regime)
%   - |alpha_s| >= 1°             (outside NACA extrapolation zone)
%   - |beta| < 20°                (not spun out)

    p.tyre_model = model;
    z_all = [];
    for k = 1:numel(z0_list)
        z0 = [z0_list(k); 0; 0];
        try
            [z, ~, ex] = fsolve( ...
                @(z) windcart_steady_residual(z, p, env, 'fixed_steer'), ...
                z0, opts);
            [r_chk, info] = windcart_steady_residual(z, p, env, 'fixed_steer');

            if ex <= 0 || norm(r_chk) >= 1e-6,     continue; end
            if info.rolled_over,                   continue; end % <--- NEW LINE
            if z(1) < 0.5,                         continue; end

            V    = hypot(z(1), z(2));
            beta = atan2(z(2), z(1));
            a_s  = recover_alpha_s(z, env);

            if V > 8 * env.v_tw + 5,               continue; end
            if abs(a_s) < pi/180,                  continue; end
            if abs(beta) > 20 * pi/180,            continue; end

            z_all = [z_all; z(:)'];  %#ok<AGROW>
        catch
            % fsolve error -> skip
        end
    end

    % Deduplicate
    if ~isempty(z_all)
        tol  = 1e-3;
        uniq = z_all(1,:);
        for i = 2:size(z_all,1)
            is_new = true;
            for j = 1:size(uniq,1)
                if norm(z_all(i,:) - uniq(j,:)) < tol
                    is_new = false; break;
                end
            end
            if is_new, uniq = [uniq; z_all(i,:)]; end %#ok<AGROW>
        end
        z_all = uniq;
        [~, i] = max(z_all(:,1));
        z_fast = z_all(i,:)';
    else
        z_fast = [];
    end
end

function print_solutions(z_all, env)
    if isempty(z_all)
        fprintf('    (none)\n');
        return;
    end
    for i = 1:size(z_all,1)
        z = z_all(i,:)';
        V    = hypot(z(1), z(2));
        beta = atan2(z(2), z(1));
        a_s  = recover_alpha_s(z, env);
        vaw  = recover_v_aw(z, env);
        fprintf('    V=%7.3f  beta=%6.3f°  r=%+10.6f  alpha_s=%6.2f°  v_aw=%6.2f\n', ...
            V, beta*180/pi, z(3), a_s*180/pi, vaw);
    end
end

function report_against_paper(z, p, env)
    u = z(1);  v = z(2);  r = z(3);
    V    = hypot(u, v);
    beta = atan2(v, u);

    psi = 0;  alpha_tw = env.phi + beta;
    v_aw_x = -env.v_tw*cos(alpha_tw-psi) - u;
    v_aw_y = -env.v_tw*sin(alpha_tw-psi) - v;
    v_aw   = hypot(v_aw_x, v_aw_y);
    alpha_aw = atan2(-v_aw_y, -v_aw_x) - beta;
    alpha_s  = alpha_aw + beta - env.delta_s;

    [CL, CD] = NACA(alpha_s);
    L  = 0.5*p.rho_air*v_aw^2*CL*p.A_v;
    D  = 0.5*p.rho_air*v_aw^2*CD*p.A_v;
    Fy_s = L*cos(alpha_aw+beta) + D*sin(alpha_aw+beta);
    dFzr = (p.M * r * u * p.h - Fy_s * (p.h + p.h_r)) / p.tr;

    fprintf('    %-10s %10s %12s\n', 'quantity', 'paper', 'sim');
    fprintf('    %-10s %10.2f %12.3f\n', 'V [m/s]',   15.7, V);
    fprintf('    %-10s %10.2f %12.3f\n', 'beta [°]',  -0.8, beta*180/pi);
    fprintf('    %-10s %10.2f %12.3f\n', 'a_aw [°]',   9.3, alpha_aw*180/pi);
    fprintf('    %-10s %10.2f %12.3f\n', 'a_s [°]',    3.5, alpha_s*180/pi);
    fprintf('    %-10s %10.2f %12.3f\n', 'L [N]',    220.0, L);
    fprintf('    %-10s %10.2f %12.3f\n', 'D [N]',      4.8, D);
    fprintf('    %-10s %10.1f %12.1f\n', 'dFzr [N]', 386.5, dFzr);
    fprintf('    %-10s %10s %12.3f\n',   'r [rad/s]','(n/a)', r);
    fprintf('    %-10s %10s %12.3f\n',   'v_aw [m/s]','(~18.7)', v_aw);
end

function alpha_s = recover_alpha_s(z, env)
    u = z(1);  v = z(2);
    beta = atan2(v, u);
    psi  = 0;  alpha_tw = env.phi + beta;
    v_aw_x = -env.v_tw*cos(alpha_tw-psi) - u;
    v_aw_y = -env.v_tw*sin(alpha_tw-psi) - v;
    alpha_aw = atan2(-v_aw_y, -v_aw_x) - beta;
    alpha_s  = alpha_aw + beta - env.delta_s;
end

function v_aw = recover_v_aw(z, env)
    u = z(1);  v = z(2);
    beta = atan2(v, u);
    psi  = 0;  alpha_tw = env.phi + beta;
    v_aw_x = -env.v_tw*cos(alpha_tw-psi) - u;
    v_aw_y = -env.v_tw*sin(alpha_tw-psi) - v;
    v_aw   = hypot(v_aw_x, v_aw_y);
end