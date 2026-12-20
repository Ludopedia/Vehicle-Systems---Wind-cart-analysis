% deepseek_testscript.m — Section 3.1 verification + Fig. 8 polar (Linear vs Dugoff)
%
% Requires: set_vehicle_param.m, equations_of_motion.m, NACA.m,
%           tyre_model_Dugoff.m, windcart_steady_residual.m

clear; clc; close all;

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air = 1.225;
p.Ca_f    = 3400;     % front wheel/axle [N/rad]
p.Ca_r    = 3400;     % per rear wheel -> rear axle = 6800 N/rad
p.wheel_speed_unit = 'rev_s';
p.CoE_height = 1.70;

% Optional sensitivity toggles to test Reina & Foglia (2019) conventions:
% p.CoE_height       = p.h + p.h_r;   % 2.00 m (Fig. 5 / Eq. 20) vs 1.70 m (Table 1 literal)
% p.wheel_speed_unit = 'rad_s';       % 'rad_s' vs 'rev_s' in Eq. (19)

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');

%% ================= A) Section 3.1 point comparison =================
cases = {
    struct('name', 'phi =  60°  (paper text value, course-relative)',      'phi_deg',  60, 'v_tw', 5)
    struct('name', 'phi =  40°  (geometry-consistent with alpha_aw=9.3°)', 'phi_deg',  40, 'v_tw', 5)
    struct('name', 'phi = 120°  (broad reach check)',                      'phi_deg', 120, 'v_tw', 5)
};

delta_s_deg = 5;
delta_t_deg = 0;
z0_list     = [5; 10; 15; 20; 25; 30];

for c = 1:numel(cases)
    tc          = cases{c};
    env         = struct();
    env.v_tw    = tc.v_tw;
    env.phi     = tc.phi_deg * pi/180;
    env.delta_s = delta_s_deg * pi/180;
    env.delta_t = delta_t_deg * pi/180;

    fprintf('\n============================================================\n');
    fprintf('%s\n', tc.name);
    fprintf('  v_tw=%.1f m/s   phi=%.1f°   delta_s=%.1f°   delta_t=%.1f°\n', ...
        env.v_tw, tc.phi_deg, delta_s_deg, delta_t_deg);
    fprintf('============================================================\n');

    % Do NOT pre-filter rollover here so mathematical equilibria remain visible
    tic;
    [zL_fast, zL_all] = solve_multistart(p, env, opts, z0_list, 'linear', false);
    [zD_fast, zD_all] = solve_multistart(p, env, opts, z0_list, 'dugoff', false);
    fprintf('  (%d linear + %d dugoff equilibria in %.2f s)\n', ...
        size(zL_all,1), size(zD_all,1), toc);

    fprintf('\n  Linear model — mathematical equilibria:\n');
    print_solutions(zL_all, p, env);

    fprintf('  Dugoff model — mathematical equilibria:\n');
    print_solutions(zD_all, p, env);

    if isempty(zL_fast)
        fprintf('\n  WARNING: no equilibrium found for this case.\n');
        continue;
    end

    fprintf('\n  --- Fastest linear equilibrium vs paper (Section 3.1) ---\n');
    report_against_paper(zL_fast, p, env);

    if ~isempty(zD_fast)
        fprintf('\n  --- Linear vs Dugoff (fastest equilibrium) ---\n');
        fprintf('    linear: u=%9.4f   v=%9.4f   r=%+12.6f   beta=%+7.3f°\n', ...
            zL_fast, atan2(zL_fast(2), zL_fast(1))*180/pi);
        fprintf('    dugoff: u=%9.4f   v=%9.4f   r=%+12.6f   beta=%+7.3f°\n', ...
            zD_fast, atan2(zD_fast(2), zD_fast(1))*180/pi);
        fprintf('    delta : du=%+.2e  dv=%+.2e  dr=%+.2e\n', zD_fast - zL_fast);
    end
end

%% ================= B) Performance polar (paper Fig. 8a & 8b) =================
fprintf('\n\n============================================================\n');
fprintf('B) Polar V_max(phi) — v_tw = 8 m/s (Fig. 8a & 8b reconstruction)\n');
fprintf('   Solid: rollover-constrained | Dashed: unconstrained | Dugoff\n');
fprintf('============================================================\n');

env_p         = struct();
env_p.v_tw    = 8.0;
env_p.delta_t = 0.0;

phi_sweep = 20:5:175;
ds_grid   = 0:0.5:45;   % fine enough to resolve rollover boundary smoothly

V_lin_safe  = nan(size(phi_sweep));  ds_lin_safe = nan(size(phi_sweep));
aaw_lin_safe = nan(size(phi_sweep));
V_lin_uncon = nan(size(phi_sweep));
V_dug_safe  = nan(size(phi_sweep));  ds_dug_safe = nan(size(phi_sweep));

z_seed_safe  = [15; 0; 0];
z_seed_uncon = [20; 0; 0];
z_seed_dug   = [15; 0; 0];

fprintf('\n  %4s   %11s   %9s   %11s   %11s   %9s\n', ...
    'phi', 'V_lin_safe', 'ds_opt[°]', 'V_lin_uncon', 'V_dug_safe', 'ds_dug[°]');

for k = 1:numel(phi_sweep)
    env_p.phi = phi_sweep(k) * pi/180;

    Vb_safe = NaN; dsb_safe = NaN; aaw_b = NaN; zb_safe = [];
    Vb_unc  = NaN;                              zb_unc  = [];
    Vb_dug  = NaN; dsb_dug  = NaN;              zb_dug  = [];

    for ds_deg = ds_grid
        env_p.delta_s = ds_deg * pi/180;

        % 1. Linear model (unconstrained + rollover check in one solve)
        [zf_L, ~] = solve_multistart(p, env_p, opts, ...
            unique([round(z_seed_safe(1),2); round(z_seed_uncon(1),2); 18]), 'linear', false);
        if ~isempty(zf_L)
            V_L = hypot(zf_L(1), zf_L(2));
            if isnan(Vb_unc) || V_L > Vb_unc
                Vb_unc = V_L;
                zb_unc = zf_L;
            end
            [~, info_L] = windcart_steady_residual(zf_L, setfield_copy(p,'tyre_model','linear'), env_p, 'fixed_steer');
            if ~info_L.rolled_over && (isnan(Vb_safe) || V_L > Vb_safe)
                Vb_safe  = V_L;
                dsb_safe = ds_deg;
                aaw_b    = info_L.alpha_aw * 180/pi;
                zb_safe  = zf_L;
            end
        end

        % 2. Dugoff model (rollover-constrained)
        [zf_D, ~] = solve_multistart(p, env_p, opts, ...
            unique([round(z_seed_dug(1),2); 18]), 'dugoff', true);
        if ~isempty(zf_D)
            V_D = hypot(zf_D(1), zf_D(2));
            if isnan(Vb_dug) || V_D > Vb_dug
                Vb_dug  = V_D;
                dsb_dug = ds_deg;
                zb_dug  = zf_D;
            end
        end
    end

    if ~isempty(zb_safe), z_seed_safe  = zb_safe; end
    if ~isempty(zb_unc),  z_seed_uncon = zb_unc;  end
    if ~isempty(zb_dug),  z_seed_dug   = zb_dug;  end

    V_lin_safe(k)   = Vb_safe;
    ds_lin_safe(k)  = dsb_safe;
    aaw_lin_safe(k) = aaw_b;
    V_lin_uncon(k)  = Vb_unc;
    V_dug_safe(k)   = Vb_dug;
    ds_dug_safe(k)  = dsb_dug;

    fprintf('  %4d   %11.2f   %9.2f   %11.2f   %11.2f   %9.2f\n', ...
        phi_sweep(k), Vb_safe, dsb_safe, Vb_unc, Vb_dug, dsb_dug);
end

if any(isfinite(V_lin_safe))
    [V_pk, ipk] = max(V_lin_safe);
    fprintf('\n  Linear safe peak : V_max = %.2f m/s at phi = %d°, delta_s = %.1f° (paper: 31.6 at 132°, 10°)\n', ...
        V_pk, phi_sweep(ipk), ds_lin_safe(ipk));
end
if any(isfinite(V_dug_safe))
    [Vd_pk, idpk] = max(V_dug_safe);
    fprintf('  Dugoff safe peak : V_max = %.2f m/s at phi = %d°, delta_s = %.1f°\n', ...
        Vd_pk, phi_sweep(idpk), ds_dug_safe(idpk));
end

figure('Color', 'w', 'Position', [80 80 960 480]);

ax1 = subplot(1, 2, 1);
pos1 = ax1.Position;
delete(ax1);
pax1 = polaraxes('Position', pos1);
hold(pax1, 'on');
pax1.ThetaZeroLocation = 'top';
pax1.ThetaDir          = 'clockwise';
pax1.ThetaLim          = [0 180];
polarplot(pax1, phi_sweep*pi/180, V_lin_uncon, 'k--', 'LineWidth', 1.3, 'DisplayName', 'Linear (no rollover)');
polarplot(pax1, phi_sweep*pi/180, V_lin_safe,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear (safe)');
polarplot(pax1, phi_sweep*pi/180, V_dug_safe,  'r-.', 'LineWidth', 1.6, 'DisplayName', 'Dugoff (safe)');
legend(pax1, 'Location', 'southoutside');
title(pax1, 'Fig. 8(a): V_{max}(\phi) at v_{tw} = 8 m/s');

ax2 = subplot(1, 2, 2);
pos2 = ax2.Position;
delete(ax2);
pax2 = polaraxes('Position', pos2);
hold(pax2, 'on');
pax2.ThetaZeroLocation = 'top';
pax2.ThetaDir          = 'clockwise';
pax2.ThetaLim          = [0 180];
polarplot(pax2, phi_sweep*pi/180, ds_lin_safe,  'k-',  'LineWidth', 1.6, 'DisplayName', '\delta_s^{opt} (Linear)');
polarplot(pax2, phi_sweep*pi/180, aaw_lin_safe, 'k--', 'LineWidth', 1.3, 'DisplayName', '\alpha_{aw} (Linear)');
polarplot(pax2, phi_sweep*pi/180, ds_dug_safe,  'r-.', 'LineWidth', 1.4, 'DisplayName', '\delta_s^{opt} (Dugoff)');
legend(pax2, 'Location', 'southoutside');
title(pax2, 'Fig. 8(b): Optimal \delta_s and \alpha_{aw} [deg]');



%% ================= Helper functions =================

function p2 = setfield_copy(p, fname, fval)
    p2        = p;
    p2.(fname) = fval;
end

function [z_fast, z_all] = solve_multistart(p, env, opts, z0_list, model, enforce_rollover)
    p.tyre_model = model;
    z_all = [];
    for k = 1:numel(z0_list)
        z0 = [z0_list(k); 0; 0];
        try
            [z, ~, ex] = fsolve( ...
                @(z) windcart_steady_residual(z, p, env, 'fixed_steer'), ...
                z0, opts);
            [r_chk, info] = windcart_steady_residual(z, p, env, 'fixed_steer');

            if ex <= 0 || norm(r_chk) >= 1e-6,         continue; end
            if enforce_rollover && info.rolled_over,   continue; end
            if z(1) < 0.5,                             continue; end

            V    = hypot(z(1), z(2));
            beta = atan2(z(2), z(1));

            if V > 8 * env.v_tw + 10,                  continue; end
            if abs(info.alpha_s) < 1e-3,               continue; end
            if abs(beta) > 25 * pi/180,                continue; end
            if enforce_rollover && abs(z(1) * z(3)) > 3.0, continue; end

            z_all = [z_all; z(:)']; %#ok<AGROW>
        catch
            % skip failed start
        end
    end

    if ~isempty(z_all)
        tol  = 1e-3;
        uniq = z_all(1,:);
        for i = 2:size(z_all, 1)
            if all(vecnorm(uniq - z_all(i,:), 2, 2) >= tol)
                uniq = [uniq; z_all(i,:)]; %#ok<AGROW>
            end
        end
        z_all = uniq;
        [~, idx] = max(z_all(:,1));
        z_fast = z_all(idx,:)';
    else
        z_fast = [];
    end
end

function print_solutions(z_all, p, env)
    if isempty(z_all)
        fprintf('    (none)\n');
        return;
    end
    p_tmp = setfield_copy(p, 'tyre_model', 'linear');
    for i = 1:size(z_all, 1)
        z = z_all(i,:)';
        V    = hypot(z(1), z(2));
        beta = atan2(z(2), z(1));
        [~, info] = windcart_steady_residual(z, p_tmp, env, 'fixed_steer');
        if info.rolled_over, tag = 'ROLLED OVER'; else, tag = 'safe'; end
        fprintf('    V=%7.3f  beta=%+6.3f°  r=%+9.5f  a_s=%+6.2f°  v_aw=%6.2f  Fn=[%5.1f %5.1f %6.1f] (%s)\n', ...
            V, beta*180/pi, z(3), info.alpha_s*180/pi, info.v_aw, ...
            info.Fn_raw(1), info.Fn_raw(2), info.Fn_raw(3), tag);
    end
end

function report_against_paper(z, p, env)
    p_lin = setfield_copy(p, 'tyre_model', 'linear');
    [~, info] = windcart_steady_residual(z, p_lin, env, 'fixed_steer');

    u    = z(1);  v = z(2);  r = z(3);
    V    = hypot(u, v);
    beta = atan2(v, u);

    fprintf('    %-12s %10s %12s\n',     'quantity',   'paper',  'sim');
    fprintf('    %-12s %10.2f %12.3f\n', 'V [m/s]',     15.7,    V);
    fprintf('    %-12s %10.2f %12.3f\n', 'beta [°]',    -0.8,    beta*180/pi);
    fprintf('    %-12s %10.2f %12.3f\n', 'a_aw [°]',     9.3,    info.alpha_aw*180/pi);
    fprintf('    %-12s %10.2f %12.3f\n', 'a_s [°]',      3.5,    info.alpha_s*180/pi);
    fprintf('    %-12s %10.2f %12.3f\n', 'L [N]',      220.0,    info.L_D(1));
    fprintf('    %-12s %10.2f %12.3f\n', 'D [N]',        4.8,    info.L_D(2));
    fprintf('    %-12s %10.1f %12.1f\n', 'dFzr [N]',   386.5,    info.delta_Fz);
    fprintf('    %-12s %10s %12.5f\n',   'r [rad/s]',  '(n/a)',  r);
    fprintf('    %-12s %10s %12.3f\n',   'v_aw [m/s]', '(~19.8)',info.v_aw);
    fprintf('    %-12s %10s [%5.1f, %5.1f, %6.1f]\n', 'Fn_raw [N]', '[f,rr,rl]', ...
        info.Fn_raw(1), info.Fn_raw(2), info.Fn_raw(3));
end