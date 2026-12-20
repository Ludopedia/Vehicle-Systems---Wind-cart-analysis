% deepseek_testscript.m — Validation against Reina & Foglia (2019) + Dugoff comparison
%
% Sections:
%   A) Section 3.1 single-point benchmark (v_tw = 5 m/s, delta_s = 5°, delta_t = 0°)
%   B) Section 3.2 peak benchmark at phi = 132° (v_tw = 8 m/s, delta_t = 0°)
%   C) Fig. 8(a)-(b) full performance polar (v_tw = 8 m/s, phi = 20°..175°)
%
% Requires: set_vehicle_param.m, equations_of_motion.m, NACA.m,
%           tyre_model_Dugoff.m, windcart_steady_residual.m

clear; clc; close all;

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;     % front axle cornering stiffness [N/rad]
p.Ca_r             = 3400;     % per rear wheel -> rear axle = 6800 N/rad
p.wheel_speed_unit = 'rev_s';  % Eq. (19) wheel rotation speed in rev/s
p.CoE_height       = 1.70;     % Table 1 CoE height above ground [m]

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');

fprintf('========================================================================\n');
fprintf('  WINDCART STEADY-STATE VALIDATION: REINA & FOGLIA (2019) vs. DUGOFF\n');
fprintf('========================================================================\n');


%% ================= A) Section 3.1 Single-Point Benchmark =================
fprintf('\n[A] SECTION 3.1 BENCHMARK (v_tw = 5.0 m/s, delta_s = 5.0°, delta_t = 0.0°)\n');
fprintf('------------------------------------------------------------------------\n');

z0_list = [5; 10; 15; 20; 25; 30];

env40 = struct('v_tw', 5.0, 'phi', 40*pi/180, 'delta_s', 5*pi/180, 'delta_t', 0.0);
env60 = struct('v_tw', 5.0, 'phi', 60*pi/180, 'delta_s', 5*pi/180, 'delta_t', 0.0);

[zL40, allL40] = solve_multistart(p, env40, opts, z0_list, 'linear', false);
[zD40, allD40] = solve_multistart(p, env40, opts, z0_list, 'dugoff', false);
[zL60, ~]      = solve_multistart(p, env60, opts, z0_list, 'linear', false);

fprintf('  Equilibria at phi = 40° (geometry-consistent with paper Fig. 6):\n');
print_equilibria('Linear', allL40, p, env40, 'linear');
print_equilibria('Dugoff', allD40, p, env40, 'dugoff');

fprintf('\n  Comparison against Section 3.1 reported values:\n');
report_sec31_table(p, env40, zL40, zD40, env60, zL60);


%% ================= B) Section 3.2 Benchmark at phi = 132° =================
fprintf('\n[B] SECTION 3.2 PEAK BENCHMARK AT phi = 132° (v_tw = 8.0 m/s, delta_t = 0.0°)\n');
fprintf('------------------------------------------------------------------------\n');

env132_fixed = struct('v_tw', 8.0, 'phi', 132*pi/180, 'delta_s', 10*pi/180, 'delta_t', 0.0);
[zL132_10, ~] = solve_multistart(p, env132_fixed, opts, [15; 25; 32], 'linear', true);
[zD132_10, ~] = solve_multistart(p, env132_fixed, opts, [15; 25; 32], 'dugoff', true);

% Fine sail-trim sweep (0.1° step) at exact phi = 132°
ds_fine = 5:0.1:18;
[zL132_opt, dsL132_opt] = optimize_sail_at_phi(p, 8.0, 132, ds_fine, opts, 'linear', true);
[zD132_opt, dsD132_opt] = optimize_sail_at_phi(p, 8.0, 132, ds_fine, opts, 'dugoff', true);

report_phi132_table(p, zL132_10, zL132_opt, dsL132_opt, zD132_10, zD132_opt, dsD132_opt);


%% ================= C) Full Performance Polar (Fig. 8a & 8b) =================
fprintf('\n[C] PERFORMANCE POLAR V_max(phi) (v_tw = 8.0 m/s, delta_t = 0.0°)\n');
fprintf('------------------------------------------------------------------------\n');

env_p         = struct('v_tw', 8.0, 'phi', 0.0, 'delta_s', 0.0, 'delta_t', 0.0);
phi_sweep     = 20:5:175;
ds_grid       = 0:0.5:45;

N = numel(phi_sweep);
[V_lin_safe, ds_lin_safe, aaw_lin_safe, V_lin_uncon, V_dug_safe, ds_dug_safe] = deal(nan(1, N));

u_seed_safe  = 15;
u_seed_uncon = 20;
u_seed_dug   = 15;

fprintf('  %5s | %10s %8s %8s | %11s | %10s %8s\n', ...
    'phi', 'V_lin[m/s]', 'ds_lin', 'a_aw', 'V_uncon[m/s]', 'V_dug[m/s]', 'ds_dug');
fprintf('  ------+------------------------------+-------------+--------------------\n');

for k = 1:N
    env_p.phi = phi_sweep(k) * pi/180;

    Vb_safe = NaN; dsb_safe = NaN; aaw_b = NaN;
    Vb_unc  = NaN;
    Vb_dug  = NaN; dsb_dug  = NaN;

    for ds_deg = ds_grid
        env_p.delta_s = ds_deg * pi/180;

        % 1. Linear model (unconstrained + rollover-safe check)
        seeds_L = unique([round(u_seed_safe, 2); round(u_seed_uncon, 2); 18]);
        [zf_L, ~] = solve_multistart(p, env_p, opts, seeds_L, 'linear', false);
        if ~isempty(zf_L)
            V_L = hypot(zf_L(1), zf_L(2));
            if isnan(Vb_unc) || V_L > Vb_unc
                Vb_unc = V_L;
            end
            info_L = eval_info(zf_L, p, env_p, 'linear');
            if ~info_L.rolled_over && (isnan(Vb_safe) || V_L > Vb_safe)
                Vb_safe  = V_L;
                dsb_safe = ds_deg;
                aaw_b    = info_L.alpha_aw * 180/pi;
            end
        end

        % 2. Dugoff model (rollover-safe)
        seeds_D = unique([round(u_seed_dug, 2); 18]);
        [zf_D, ~] = solve_multistart(p, env_p, opts, seeds_D, 'dugoff', true);
        if ~isempty(zf_D)
            V_D = hypot(zf_D(1), zf_D(2));
            if isnan(Vb_dug) || V_D > Vb_dug
                Vb_dug  = V_D;
                dsb_dug = ds_deg;
            end
        end
    end

    if isfinite(Vb_safe), u_seed_safe  = Vb_safe; end
    if isfinite(Vb_unc),  u_seed_uncon = Vb_unc;  end
    if isfinite(Vb_dug),  u_seed_dug   = Vb_dug;  end

    V_lin_safe(k)   = Vb_safe;
    ds_lin_safe(k)  = dsb_safe;
    aaw_lin_safe(k) = aaw_b;
    V_lin_uncon(k)  = Vb_unc;
    V_dug_safe(k)   = Vb_dug;
    ds_dug_safe(k)  = dsb_dug;

    fprintf('  %4d° | %10.2f %7.1f° %7.1f° | %11.2f | %10.2f %7.1f°\n', ...
        phi_sweep(k), Vb_safe, dsb_safe, aaw_b, Vb_unc, Vb_dug, dsb_dug);
end

[V_pk, ipk]   = max(V_lin_safe);
[Vd_pk, idpk] = max(V_dug_safe);
fprintf('  ------+------------------------------+-------------+--------------------\n');
fprintf('  Global Polar Peak (Paper Fig. 8a: 31.60 m/s at phi = 132°, delta_s = 10.0°):\n');
fprintf('    Linear (safe) : V_max = %5.2f m/s (%+5.1f%%) at phi = %3d°, delta_s = %4.1f°\n', ...
    V_pk, (V_pk - 31.6)/31.6*100, phi_sweep(ipk), ds_lin_safe(ipk));
fprintf('    Dugoff (safe) : V_max = %5.2f m/s (%+5.1f%%) at phi = %3d°, delta_s = %4.1f°\n\n', ...
    Vd_pk, (Vd_pk - 31.6)/31.6*100, phi_sweep(idpk), ds_dug_safe(idpk));

%% ================= Plots: Fig. 8(a) and Fig. 8(b) =================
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
polarplot(pax1, 132*pi/180, 31.6, 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'y', 'DisplayName', 'Paper peak (132°, 31.6 m/s)');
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


%% ================= Helper Functions =================

function info = eval_info(z, p, env, model)
    p.tyre_model = model;
    [~, info] = windcart_steady_residual(z, p, env, 'fixed_steer');
end

function [z_best, ds_best] = optimize_sail_at_phi(p, v_tw, phi_deg, ds_grid, opts, model, enforce_rollover)
    env = struct('v_tw', v_tw, 'phi', phi_deg*pi/180, 'delta_s', 0.0, 'delta_t', 0.0);
    V_best = -inf; z_best = []; ds_best = NaN;
    u_seed = 20;

    for ds_deg = ds_grid
        env.delta_s = ds_deg * pi/180;
        [zf, ~] = solve_multistart(p, env, opts, unique([round(u_seed, 2); 18; 28]), model, enforce_rollover);
        if ~isempty(zf)
            V = hypot(zf(1), zf(2));
            if V > V_best
                V_best  = V;
                z_best  = zf;
                ds_best = ds_deg;
                u_seed  = zf(1);
            end
        end
    end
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

            if ex <= 0 || norm(r_chk) >= 1e-6,             continue; end
            if enforce_rollover && info.rolled_over,       continue; end
            if z(1) < 0.5,                                 continue; end

            V    = hypot(z(1), z(2));
            beta = atan2(z(2), z(1));

            if V > 8 * env.v_tw + 10,                      continue; end
            if abs(info.alpha_s) < 1e-3,                   continue; end
            if abs(beta) > 25 * pi/180,                    continue; end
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

function print_equilibria(label, z_all, p, env, model)
    if isempty(z_all)
        fprintf('    %-6s : (no equilibrium found)\n', label);
        return;
    end
    for i = 1:size(z_all, 1)
        z    = z_all(i,:)';
        info = eval_info(z, p, env, model);
        V    = hypot(z(1), z(2));
        beta = atan2(z(2), z(1)) * 180/pi;
        if info.rolled_over, tag = 'ROLLED OVER'; else, tag = 'safe'; end
        fprintf('    %-6s #%d : V=%6.2f m/s | beta=%+6.2f° | r=%+8.4f rad/s | a_s=%5.2f° | Fn_rl=%+6.1f N (%s)\n', ...
            label, i, V, beta, z(3), info.alpha_s*180/pi, info.Fn_raw(3), tag);
    end
end

function report_sec31_table(p, env40, zL40, zD40, env60, zL60)
    Fn_r_static = 0.5 * (p.a / p.L) * p.M * p.g; % 312.14 N per rear wheel

    iL40 = eval_info(zL40, p, env40, 'linear');
    iD40 = eval_info(zD40, p, env40, 'dugoff');
    iL60 = eval_info(zL60, p, env60, 'linear');

    fprintf('    %-18s | %10s | %12s | %12s | %14s\n', ...
        'Quantity', 'Paper 3.1', 'Linear (40°)', 'Dugoff (40°)', 'Linear (60°*)');
    fprintf('    -------------------+------------+--------------+--------------+---------------\n');
    fprintf('    %-18s | %10.2f | %12.2f | %12.2f | %14.2f\n', 'V [m/s]', ...
        15.70, hypot(zL40(1),zL40(2)), hypot(zD40(1),zD40(2)), hypot(zL60(1),zL60(2)));
    fprintf('    %-18s | %10.2f | %+12.2f | %+12.2f | %+14.2f\n', 'beta [°]', ...
        -0.80, atan2(zL40(2),zL40(1))*180/pi, atan2(zD40(2),zD40(1))*180/pi, atan2(zL60(2),zL60(1))*180/pi);
    fprintf('    %-18s | %10.2f | %12.2f | %12.2f | %14.2f\n', 'alpha_aw [°]', ...
        9.30, iL40.alpha_aw*180/pi, iD40.alpha_aw*180/pi, iL60.alpha_aw*180/pi);
    fprintf('    %-18s | %10.2f | %12.2f | %12.2f | %14.2f\n', 'alpha_s [°]', ...
        3.50, iL40.alpha_s*180/pi, iD40.alpha_s*180/pi, iL60.alpha_s*180/pi);
    fprintf('    %-18s | %10.1f | %12.1f | %12.1f | %14.1f\n', 'Lift L [N]', ...
        220.0, iL40.L_D(1), iD40.L_D(1), iL60.L_D(1));
    fprintf('    %-18s | %10.2f | %12.2f | %12.2f | %14.2f\n', 'Drag D [N]', ...
        4.80, iL40.L_D(2), iD40.L_D(2), iL60.L_D(2));
    fprintf('    %-18s | %+9.0f%% | %+11.0f%% | %+11.0f%% | %+13.0f%%\n', 'Rear-R load shift', ...
        +83, (iL40.Fn_raw(2)-Fn_r_static)/Fn_r_static*100, ...
             (iD40.Fn_raw(2)-Fn_r_static)/Fn_r_static*100, ...
             (iL60.Fn_raw(2)-Fn_r_static)/Fn_r_static*100);
    fprintf('    %-18s | %+9.0f%% | %+11.0f%% | %+11.0f%% | %+13.0f%%\n', 'Rear-L load shift', ...
        -90, (iL40.Fn_raw(3)-Fn_r_static)/Fn_r_static*100, ...
             (iD40.Fn_raw(3)-Fn_r_static)/Fn_r_static*100, ...
             (iL60.Fn_raw(3)-Fn_r_static)/Fn_r_static*100);
    fprintf('    %-18s | %10s | %+12.4f | %+12.4f | %+14.4f\n', 'Yaw rate r [rad/s]', ...
        '(n/a)', zL40(3), zD40(3), zL60(3));
    fprintf('    *Note: phi = 60° (text nominal) rolls over (Fn_rl = %.1f N); phi = 40° matches Fig. 6.\n', ...
        iL60.Fn_raw(3));
end

function report_phi132_table(p, zL_10, zL_opt, dsL_opt, zD_10, zD_opt, dsD_opt)
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', ...
        'Quantity (phi=132°)', 'Paper 3.2', 'Lin (ds=10°)', 'Lin (opt)', 'Dug (ds=10°)', 'Dug (opt)');
    fprintf('    ---------------------+------------+-------------------------+-------------------------\n');

    cols_z  = {zL_10, zL_opt, zD_10, zD_opt};
    cols_ds = [10.0,  dsL_opt, 10.0, dsD_opt];
    models  = {'linear', 'linear', 'dugoff', 'dugoff'};

    V_vals   = nan(1,4); beta_vals = nan(1,4); r_vals = nan(1,4);
    aaw_vals = nan(1,4); as_vals   = nan(1,4); Fn_rl  = nan(1,4);

    for j = 1:4
        zj = cols_z{j};
        if ~isempty(zj)
            env_j = struct('v_tw', 8.0, 'phi', 132*pi/180, 'delta_s', cols_ds(j)*pi/180, 'delta_t', 0.0);
            inf_j = eval_info(zj, p, env_j, models{j});
            V_vals(j)    = hypot(zj(1), zj(2));
            beta_vals(j) = atan2(zj(2), zj(1)) * 180/pi;
            r_vals(j)    = zj(3);
            aaw_vals(j)  = inf_j.alpha_aw * 180/pi;
            as_vals(j)   = inf_j.alpha_s * 180/pi;
            Fn_rl(j)     = inf_j.Fn_raw(3);
        end
    end

    fprintf('    %-20s | %10.2f | %12s %12s | %12s %12s\n', 'delta_s [°]', 10.0, ...
        fmt_num(cols_ds(1),'%12.2f'), fmt_num(cols_ds(2),'%12.2f'), ...
        fmt_num(cols_ds(3),'%12.2f'), fmt_num(cols_ds(4),'%12.2f'));
    fprintf('    %-20s | %10.2f | %12s %12s | %12s %12s\n', 'V [m/s]', 31.60, ...
        fmt_num(V_vals(1),'%12.2f'), fmt_num(V_vals(2),'%12.2f'), ...
        fmt_num(V_vals(3),'%12.2f'), fmt_num(V_vals(4),'%12.2f'));
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', 'Diff vs. 31.6 m/s', '0.0%', ...
        fmt_pct(V_vals(1),31.6), fmt_pct(V_vals(2),31.6), ...
        fmt_pct(V_vals(3),31.6), fmt_pct(V_vals(4),31.6));
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', 'alpha_aw [°]', '(~13.5)', ...
        fmt_num(aaw_vals(1),'%12.2f'), fmt_num(aaw_vals(2),'%12.2f'), ...
        fmt_num(aaw_vals(3),'%12.2f'), fmt_num(aaw_vals(4),'%12.2f'));
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', 'alpha_s [°]', '(~3.5)', ...
        fmt_num(as_vals(1),'%12.2f'), fmt_num(as_vals(2),'%12.2f'), ...
        fmt_num(as_vals(3),'%12.2f'), fmt_num(as_vals(4),'%12.2f'));
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', 'beta [°]', '(n/a)', ...
        fmt_num(beta_vals(1),'%+12.2f'), fmt_num(beta_vals(2),'%+12.2f'), ...
        fmt_num(beta_vals(3),'%+12.2f'), fmt_num(beta_vals(4),'%+12.2f'));
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', 'Yaw rate r [rad/s]', '(n/a)', ...
        fmt_num(r_vals(1),'%+12.4f'), fmt_num(r_vals(2),'%+12.4f'), ...
        fmt_num(r_vals(3),'%+12.4f'), fmt_num(r_vals(4),'%+12.4f'));
    fprintf('    %-20s | %10s | %12s %12s | %12s %12s\n', 'Inner rear Fn_rl [N]', '>= 0', ...
        fmt_num(Fn_rl(1),'%12.1f'), fmt_num(Fn_rl(2),'%12.1f'), ...
        fmt_num(Fn_rl(3),'%12.1f'), fmt_num(Fn_rl(4),'%12.1f'));
end

function s = fmt_num(val, spec)
    if isnan(val), s = sprintf('%12s', 'ROLLED OVER');
    else,          s = sprintf(spec, val);
    end
end

function s = fmt_pct(val, ref)
    if isnan(val), s = sprintf('%12s', '---');
    else,          s = sprintf('%+11.1f%%', (val - ref)/ref * 100);
    end
end