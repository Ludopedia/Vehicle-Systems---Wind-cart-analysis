% plot_sec3_validation_polar.m — Section 3 Validation Polar (Fig. 8a & 8b, delta_t = 0°)
% Exports: fig_validation_polar_fig8.png

clear; clc; close all;

%% ================= Speed & Quality Toggles =================
DRAFT_MODE   = false;  % true: fast preview (<0.5 s, 150 DPI) | false: report quality (~2 s, 300 DPI)
USE_PARALLEL = true;   % true: multithreaded parfor ('Threads') | false: serial

%% ================= Validated Baseline Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu               = 0.75;
p.mu_r             = 0.0;

p_lin = p; p_lin.tyre_model = 'linear';
p_dug = p; p_dug.tyre_model = 'dugoff';

if DRAFT_MODE
    phi_sweep = 20:10:175;
    dpi_out   = 150;
else
    phi_sweep = 20:2.5:175;
    dpi_out   = 300;
end

opts_lin = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'trust-region-dogleg', ...
    'FunctionTolerance', 1e-9, 'StepTolerance', 1e-9, 'MaxIterations', 40);

opts_dug = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 80);

nw = get_worker_count(USE_PARALLEL);
N  = numel(phi_sweep);
[V_lin_safe, ds_lin_safe, aaw_lin_safe, V_lin_uncon, V_dug_safe, ds_dug_safe] = deal(nan(1, N));

tic;
parfor (k = 1:N, nw)
    [V_lin_safe(k), ds_lin_safe(k), aaw_lin_safe(k), V_lin_uncon(k), ...
     V_dug_safe(k), ds_dug_safe(k)] = ...
        solve_sec3_point(phi_sweep(k), 8.0, p_lin, p_dug, ~DRAFT_MODE, opts_lin, opts_dug);
end
fprintf('Section 3 polar computed in %.2f s (DRAFT_MODE=%d, workers=%d)\n', toc, DRAFT_MODE, nw);

%% ================= Plot & Export Fig. 8(a)-(b) (Clean Symmetric Legends) =================
fig = figure('Color', 'w', 'Position', [80, 80, 960, 520]);

pax1 = polaraxes(fig, 'Units', 'normalized', 'Position', [0.06, 0.25, 0.38, 0.62]);
hold(pax1, 'on');
pax1.ThetaZeroLocation = 'top';
pax1.ThetaDir          = 'clockwise';
pax1.ThetaLim          = [0 180];
rlim(pax1, [0 60]);
pax1.ThetaTick = 0:15:180;  pax1.RTick = 0:10:60;

polarplot(pax1, phi_sweep*pi/180, V_lin_uncon, 'k--', 'LineWidth', 1.3, ...
    'DisplayName', 'Linear (no rollover limit)');
polarplot(pax1, phi_sweep*pi/180, V_lin_safe,  'k-',  'LineWidth', 1.8, ...
    'DisplayName', 'Linear (rollover-safe)');
polarplot(pax1, phi_sweep*pi/180, V_dug_safe,  'r-.', 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (safe)');

pax2 = polaraxes(fig, 'Units', 'normalized', 'Position', [0.55, 0.25, 0.38, 0.62]);
hold(pax2, 'on');
pax2.ThetaZeroLocation = 'top';
pax2.ThetaDir          = 'clockwise';
pax2.ThetaLim          = [0 180];
rlim(pax2, [0 18]);
pax2.ThetaTick = 0:15:180;  pax2.RTick = 0:2:18;

polarplot(pax2, phi_sweep*pi/180, ds_lin_safe,  'k-',  'LineWidth', 1.7, ...
    'DisplayName', '\delta_s^{opt} (Linear)');
polarplot(pax2, phi_sweep*pi/180, aaw_lin_safe, 'k--', 'LineWidth', 1.3, ...
    'DisplayName', '\alpha_{aw} (Linear)');
polarplot(pax2, phi_sweep*pi/180, ds_dug_safe,  'r-.', 'LineWidth', 1.6, ...
    'DisplayName', '\delta_s^{opt} (Dugoff)');

%% ================= Paper Reference Overlay & Error Metrics =================
% High-res pixel-calibrated readings from Fig. 8(a) (un-rotated -90 deg, scaled 70/50 for Ring 7)
phi_pap_V  = [ 31.4,  46.4,  60.8,  75.5,  90.7, 104.9, 119.7, 132.0, 134.5, 149.2, 164.5, 172.6];
V_pap_safe = [16.76, 20.73, 23.55, 26.61, 29.89, 30.69, 31.37, 31.60, 31.78, 29.05, 24.35, 13.47];

% Fig. 8(b) optimal sail trim readings
phi_pap_ds = [ 30,   45,   60,   75,   90,  105,  120,  132,  135,  150,  165];
ds_pap_opt = [ 6.8,  9.8, 11.8, 12.9, 13.3, 13.0, 11.8, 10.0,  9.8,  6.8,  1.5];

polarplot(pax1, phi_pap_V*pi/180, V_pap_safe, 'ko', 'MarkerSize', 5.5, ...
    'MarkerFaceColor', [1 0.85 0.1], 'DisplayName', 'Paper Fig. 8(a) (digitized)');

polarplot(pax2, phi_pap_ds*pi/180, ds_pap_opt, 'ko', 'MarkerSize', 5.5, ...
    'MarkerFaceColor', [1 0.85 0.1], 'DisplayName', 'Paper \delta_s^{opt} (digitized)');

lg1 = legend(pax1, 'Location', 'southoutside');
lg1.Position(2) = 0.035;
title(pax1, '(a) Maximum Speed V_{max}(\phi) at v_{tw} = 8 m/s (\delta_t = 0°)');

lg2 = legend(pax2, 'Location', 'southoutside');
lg2.Position(2) = 0.035;
title(pax2, '(b) Optimal Sail Trim \delta_s^{opt} and \alpha_{aw} [deg]');

% Quantitative comparison printed to Command Window for Section 3.2 prose
V_sim_interp  = interp1(phi_sweep, V_lin_safe,  phi_pap_V,  'pchip');
ds_sim_interp = interp1(phi_sweep, ds_lin_safe, phi_pap_ds, 'pchip');
rmse_V  = sqrt(mean((V_sim_interp - V_pap_safe).^2));
mape_V  = mean(abs(V_sim_interp - V_pap_safe) ./ V_pap_safe) * 100;
rmse_ds = sqrt(mean((ds_sim_interp - ds_pap_opt).^2));

fprintf('  Validation vs. Fig. 8: V_max RMSE = %.2f m/s (MAPE = %.1f%%), delta_s RMSE = %.2f°\n', ...
    rmse_V, mape_V, rmse_ds);

export_png(fig, 'fig_validation_polar_fig8.png', dpi_out);

fprintf('  Validation vs. Fig. 8: V_max RMSE = %.2f m/s (MAPE = %.1f%%), delta_s RMSE = %.2f°\n', ...
    rmse_V, mape_V, rmse_ds);

export_png(fig, 'fig_validation_polar_fig8.png', dpi_out);
rmse_V  = sqrt(mean((V_sim_interp - V_pap_safe).^2));
mape_V  = mean(abs(V_sim_interp - V_pap_safe) ./ V_pap_safe) * 100;
rmse_ds = sqrt(mean((ds_sim_interp - ds_pap_opt).^2));

fprintf('  Validation vs. Fig. 8: V_max RMSE = %.2f m/s (MAPE = %.1f%%), delta_s RMSE = %.2f°\n', ...
    rmse_V, mape_V, rmse_ds);

export_png(fig, 'fig_validation_polar_fig8.png', dpi_out);


%% ================= Local Functions =================

function [V_Ls, ds_Ls, aaw_Ls, V_Lu, V_Ds, ds_Ds] = ...
        solve_sec3_point(phi_deg, v_tw, p_lin, p_dug, do_refine, opts_lin, opts_dug)

    phi = phi_deg * pi/180;
    env = struct('v_tw', v_tw, 'phi', phi, 'delta_s', 0.0, 'delta_t', 0.0);

    [V_Lu, z_Lu, ds_Lu] = golden_max_speed(p_lin, env, 0.0, min(18, max(4, phi_deg - 4)), ...
        opts_lin, false, 8);

    [~, inf_Lu] = windcart_steady_residual(z_Lu, p_lin, set_ds(env, ds_Lu), 'fixed_steer');
    if ~inf_Lu.rolled_over
        V_Ls = V_Lu; ds_Ls = ds_Lu; aaw_Ls = inf_Lu.alpha_aw * 180/pi; z_Ls = z_Lu;
    else
        w0 = [0.65 * z_Lu(1); z_Lu(2); z_Lu(3); (ds_Lu + 5.5) * pi/180];
        [w_sol, ~, ex] = fsolve(@(w) rollover_boundary_res(w, p_lin, env), w0, opts_lin);
        [r4, inf_b]    = rollover_boundary_res(w_sol, p_lin, env);
        if ex > 0 && norm(r4) < 1e-6 && w_sol(1) > 1.0 && w_sol(4) >= 0
            z_Ls   = w_sol(1:3);
            V_Ls   = hypot(z_Ls(1), z_Ls(2));
            ds_Ls  = w_sol(4) * 180/pi;
            aaw_Ls = inf_b.alpha_aw * 180/pi;
        else
            [V_Ls, ds_Ls, z_Ls, inf_b] = fallback_bisect_lin(p_lin, env, ds_Lu, opts_lin);
            aaw_Ls = inf_b.alpha_aw * 180/pi;
        end
    end

    ds_hi = min(24, ds_Ls + 4.5);
    ds_lo = max(0,  ds_Ls - 0.2);
    if do_refine, step_d = 0.25; else, step_d = 0.75; end
    ds_vec = ds_hi : -step_d : ds_lo;

    z_seed = z_Ls;
    V_Ds   = NaN; ds_Ds = NaN;
    ds_last_ok = NaN; z_last_ok = []; ds_first_fail = NaN;

    for i = 1:numel(ds_vec)
        env_i = set_ds(env, ds_vec(i));
        [zi, ~, oki] = solve_dug_step(p_dug, env_i, z_seed, opts_dug);
        if oki
            Vi = hypot(zi(1), zi(2));
            if isfinite(V_Ds) && Vi < V_Ds - 1.5
                ds_first_fail = ds_vec(i); break;
            end
            z_seed = zi; ds_last_ok = ds_vec(i); z_last_ok = zi;
            if isnan(V_Ds) || Vi > V_Ds
                V_Ds = Vi; ds_Ds = ds_vec(i);
            end
        elseif isfinite(ds_last_ok)
            ds_first_fail = ds_vec(i); break;
        end
    end

    if do_refine && isfinite(ds_last_ok) && isfinite(ds_first_fail)
        ds_ok = ds_last_ok; ds_fail = ds_first_fail; z_ok = z_last_ok;
        for b = 1:10
            ds_mid = 0.5 * (ds_ok + ds_fail);
            [zm, ~, okm] = solve_dug_step(p_dug, set_ds(env, ds_mid), z_ok, opts_dug);
            if okm && hypot(zm(1), zm(2)) >= hypot(z_ok(1), z_ok(2)) - 0.05
                ds_ok = ds_mid; z_ok = zm;
            else
                ds_fail = ds_mid;
            end
        end
        V_m = hypot(z_ok(1), z_ok(2));
        if V_m >= V_Ds, V_Ds = V_m; ds_Ds = ds_ok; end
    end
end

function [r4, info] = rollover_boundary_res(w, p_lin, env)
    env.delta_s = w(4);
    [r3, info]  = windcart_steady_residual(w(1:3), p_lin, env, 'fixed_steer');
    r4 = [r3; info.Fn_raw(3) / 100];
end

function [V_b, z_b, ds_b] = golden_max_speed(p, env, a, b, opts, enforce_roll, n_it)
    gr = (sqrt(5) - 1) / 2;
    phi = env.phi; v_tw = env.v_tw;
    V_b = -inf; z_b = [2*v_tw; 0; 0]; ds_b = 0.5*(a + b);
    d1 = b - gr*(b - a); d2 = a + gr*(b - a);
    [V1, z1] = eval_lin_ds(p, env, d1, phi, v_tw, [], opts, enforce_roll);
    [V2, z2] = eval_lin_ds(p, env, d2, phi, v_tw, [], opts, enforce_roll);
    for it = 1:n_it
        if V1 > V2
            if V1 > V_b, V_b = V1; z_b = z1; ds_b = d1; end
            b = d2; d2 = d1; V2 = V1; z2 = z1; d1 = b - gr*(b - a);
            [V1, z1] = eval_lin_ds(p, env, d1, phi, v_tw, z_b, opts, enforce_roll);
        else
            if V2 > V_b, V_b = V2; z_b = z2; ds_b = d2; end
            a = d1; d1 = d2; V1 = V2; z1 = z2; d2 = a + gr*(b - a);
            [V2, z2] = eval_lin_ds(p, env, d2, phi, v_tw, z_b, opts, enforce_roll);
        end
    end
end

function [V, z] = eval_lin_ds(p, env, ds_deg, phi, v_tw, z_seed, opts, enforce_roll)
    env.delta_s = ds_deg * pi/180;
    if isempty(z_seed)
        u_est = (v_tw * sin(phi)) / tan(env.delta_s + 3.0*pi/180) - v_tw * cos(phi);
        z0 = [min(7*v_tw, max(3.0, u_est)); 0; 0];
    else
        z0 = z_seed;
    end
    [z, ~, ex] = fsolve(@(z) windcart_steady_residual(z, p, env, 'fixed_steer'), z0, opts);
    [rc, inf]  = windcart_steady_residual(z, p, env, 'fixed_steer');
    if ex > 0 && norm(rc) < 1e-5 && z(1) > 0.5 && (~enforce_roll || ~inf.rolled_over)
        V = hypot(z(1), z(2));
    else
        V = -inf;
    end
end

function [V_Ls, ds_Ls, z_Ls, inf_Ls] = fallback_bisect_lin(p_lin, env, ds_fail, opts)
    ds_ok = min(25, ds_fail + 10);
    [V_Ls, z_Ls] = eval_lin_ds(p_lin, env, ds_ok, env.phi, env.v_tw, [], opts, true);
    for b = 1:10
        ds_m = 0.5 * (ds_ok + ds_fail);
        [Vm, zm] = eval_lin_ds(p_lin, env, ds_m, env.phi, env.v_tw, z_Ls, opts, true);
        if isfinite(Vm), ds_ok = ds_m; z_Ls = zm; V_Ls = Vm;
        else,            ds_fail = ds_m; end
    end
    ds_Ls = ds_ok;
    [~, inf_Ls] = windcart_steady_residual(z_Ls, p_lin, set_ds(env, ds_Ls), 'fixed_steer');
end

function [z, info, ok] = solve_dug_step(p_dug, env, z0, opts_dug)
    ok = false; z = []; info = struct();
    try
        [z, ~, ex]    = fsolve(@(z) windcart_steady_residual(z, p_dug, env, 'fixed_steer'), z0, opts_dug);
        [r_chk, info] = windcart_steady_residual(z, p_dug, env, 'fixed_steer');
        if ex <= 0 || norm(r_chk) >= 1e-6 || z(1) < 0.5, return; end
        if info.rolled_over || abs(z(1) * z(3)) > 3.0,   return; end
        if abs(info.alpha_s) > 15*pi/180,                return; end
        if abs(atan2(z(2), z(1))) > 20*pi/180,           return; end
        ok = true;
    catch
        ok = false;
    end
end

function env2 = set_ds(env, ds_deg)
    env2 = env; env2.delta_s = ds_deg * pi/180;
end

function nw = get_worker_count(use_parallel)
    if ~use_parallel || ~license('test', 'Distrib_Computing_Toolbox')
        nw = 0; return;
    end
    pool = gcp('nocreate');
    if isempty(pool)
        try, pool = parpool('Threads'); catch, pool = parpool(); end
    end
    nw = pool.NumWorkers;
end

function export_png(fig, fname, dpi)
    drawnow;
    out_dirs = {fullfile(pwd, 'Images')};

    for k = 1:numel(out_dirs)
        if ~isfolder(out_dirs{k}), mkdir(out_dirs{k}); end
        fpath = fullfile(out_dirs{k}, fname);
        if exist('exportgraphics', 'file') == 2
            exportgraphics(fig, fpath, 'Resolution', dpi, 'Padding', 'loose');
        else
            set(fig, 'PaperPositionMode', 'auto');
            print(fig, fpath, '-dpng', sprintf('-r%d', dpi));
        end
        fprintf('Exported %s (%d DPI)\n', fpath, dpi);
    end
end