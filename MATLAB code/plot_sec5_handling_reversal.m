% plot_sec5_handling_reversal.m — Section 5.1 Understeer-to-Oversteer Trim Reversal
% Sweeps wind intensity at phi = 90°, delta_s = 12° in constant-course mode (r = 0).
% Exports: Images/fig_sec5_handling_reversal.png (~0.5 s runtime)

clear; clc; close all;

%% ================= Speed & Quality Toggle =================
DRAFT_MODE = false;  % true: 30-pt preview (150 DPI) | false: 95-pt smooth curve (300 DPI)

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu_r             = 0.0;

p_lin  = p; p_lin.tyre_model  = 'linear';
p_asph = p; p_asph.tyre_model = 'dugoff'; p_asph.mu = 0.75; % dry asphalt
p_sand = p; p_sand.tyre_model = 'dugoff'; p_sand.mu = 0.30; % wet sand

if DRAFT_MODE
    vtw_grid = linspace(1.5, 9.2, 30);
    dpi_out  = 150;
else
    vtw_grid = linspace(1.5, 9.2, 95);
    dpi_out  = 300;
end

opts = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 80);

env = struct('v_tw', 0.0, 'phi', 90*pi/180, 'delta_s', 12*pi/180, 'delta_t', 0.0);

tic;
res_lin  = sweep_wind_handling(p_lin,  env, vtw_grid, ~DRAFT_MODE, opts);
res_asph = sweep_wind_handling(p_asph, env, vtw_grid, ~DRAFT_MODE, opts);
res_sand = sweep_wind_handling(p_sand, env, vtw_grid, ~DRAFT_MODE, opts);
fprintf('Section 5.1 handling sweep computed in %.2f s\n', toc);

%% ================= Wide 3-Panel Plot & Export =================
fig = figure('Color', 'w', 'Position', [70, 110, 1140, 390]);

% (a) Front steer angle delta_t vs lateral load transfer ratio
ax1 = axes(fig, 'Units', 'normalized', 'Position', [0.06, 0.16, 0.26, 0.73]);
hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
plot(ax1, res_lin.eta,  res_lin.dt_deg,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear');
plot(ax1, res_asph.eta, res_asph.dt_deg, 'b--', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.75)');
plot(ax1, res_sand.eta, res_sand.dt_deg, 'r-.', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.30)');
yline(ax1, 0, 'k:', 'HandleVisibility', 'off');
xline(ax1, 1, 'k:', 'Rollover', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xlim(ax1, [0, 1.05]); ylim(ax1, [-2.1, 0.35]);
xlabel(ax1, 'Load transfer \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel(ax1, 'Required steer angle \delta_t [°]');
title(ax1, '(a) Trim Angle Reversal');
legend(ax1, 'Location', 'southwest', 'FontSize', 8.5);

% (b) Leeway angle beta vs lateral load transfer ratio
ax2 = axes(fig, 'Units', 'normalized', 'Position', [0.39, 0.16, 0.26, 0.73]);
hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
plot(ax2, res_lin.eta,  res_lin.beta_deg,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear');
plot(ax2, res_asph.eta, res_asph.beta_deg, 'b--', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.75)');
plot(ax2, res_sand.eta, res_sand.beta_deg, 'r-.', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.30)');
xline(ax2, 1, 'k:', 'HandleVisibility', 'off');
xlim(ax2, [0, 1.05]);
xlabel(ax2, 'Load transfer \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel(ax2, 'Leeway angle \beta [°]');
title(ax2, '(b) Vehicle Leeway \beta');
legend(ax2, 'Location', 'southwest', 'FontSize', 8.5);

% (c) Front vs Rear slip angle magnitudes
ax3 = axes(fig, 'Units', 'normalized', 'Position', [0.72, 0.16, 0.25, 0.73]);
hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
plot(ax3, res_lin.eta,  abs(res_lin.af_deg),  'k-',  'LineWidth', 1.5, 'DisplayName', '|\alpha_f| Linear');
plot(ax3, res_lin.eta,  abs(res_lin.ar_deg),  'k:',  'LineWidth', 1.6, 'DisplayName', '|\alpha_r| Linear');
plot(ax3, res_asph.eta, abs(res_asph.af_deg), 'b-',  'LineWidth', 1.5, 'DisplayName', '|\alpha_f| Dugoff (0.75)');
plot(ax3, res_asph.eta, abs(res_asph.ar_deg), 'b--', 'LineWidth', 1.9, 'DisplayName', '|\alpha_r| Dugoff (0.75)');
plot(ax3, res_sand.eta, abs(res_sand.ar_deg), 'r-.', 'LineWidth', 1.8, 'DisplayName', '|\alpha_r| Dugoff (0.30)');
xline(ax3, 1, 'k:', 'HandleVisibility', 'off');
xlim(ax3, [0, 1.05]);
xlabel(ax3, 'Load transfer \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel('Tyre slip magnitude [°]');
title(ax3, '(c) Front vs. Rear Axle Slip');
legend(ax3, 'Location', 'northwest', 'FontSize', 8.2);

export_png(fig, 'fig_sec5_handling_reversal.png', dpi_out);


%% ================= Local Functions =================

function out = sweep_wind_handling(p, env, vtw_grid, do_bisect, opts)
    M = numel(vtw_grid);
    [out.v_tw, out.V, out.dt_deg, out.beta_deg, out.eta, out.af_deg, out.ar_deg] = deal(nan(1, M + 1));

    z_prev = []; last_i = 0; vtw_fail = NaN;
    for i = 1:M
        env.v_tw = vtw_grid(i);
        if isempty(z_prev)
            u_est = (env.v_tw * sin(env.phi)) / tan(env.delta_s + 3.5*pi/180);
            z_try = [max(3.0, u_est); 0; 0];
        else
            z_try = [z_prev(1) * (vtw_grid(i)/vtw_grid(i-1)); z_prev(2); z_prev(3)];
        end

        [z, info, ok] = solve_pt(p, env, z_try, opts);
        if ~ok || info.rolled_over
            vtw_fail = env.v_tw;
            break;
        end
        z_prev = z; last_i = i;
        out = store_pt(out, i, env.v_tw, z, info);
    end

    if do_bisect && last_i > 0 && isfinite(vtw_fail)
        v_ok = vtw_grid(last_i); z_ok = z_prev; inf_ok = [];
        for b = 1:12
            v_mid = 0.5 * (v_ok + vtw_fail);
            env.v_tw = v_mid;
            [zm, infm, okm] = solve_pt(p, env, z_ok, opts);
            if okm && ~infm.rolled_over && abs(zm(1) - z_ok(1)) < 2.5
                v_ok = v_mid; z_ok = zm; inf_ok = infm;
            else
                vtw_fail = v_mid;
            end
        end
        if ~isempty(inf_ok)
            out = store_pt(out, last_i + 1, v_ok, z_ok, inf_ok);
        end
    end
end

function out = store_pt(out, idx, v_tw, z, info)
    Fn_r_half         = 0.5 * (info.Fn_raw(2) + info.Fn_raw(3));
    out.v_tw(idx)     = v_tw;
    out.V(idx)        = hypot(z(1), z(2));
    out.dt_deg(idx)   = z(3) * 180/pi;
    out.beta_deg(idx) = atan2(z(2), z(1)) * 180/pi;
    out.eta(idx)      = abs(info.delta_Fz) / Fn_r_half;
    out.af_deg(idx)   = info.alpha(1) * 180/pi;
    out.ar_deg(idx)   = info.alpha(2) * 180/pi;
end

function [z, info, ok] = solve_pt(p, env, z0, opts)
    ok = false; z = []; info = struct();
    try
        [z, ~, ex]    = fsolve(@(z) windcart_steady_residual(z, p, env, 'trim_steer_straight'), z0, opts);
        [r_chk, info] = windcart_steady_residual(z, p, env, 'trim_steer_straight');
        if ex <= 0 || norm(r_chk) >= 1e-6 || z(1) < 0.5, return; end
        if abs(info.alpha_s) > 15*pi/180,                return; end
        if abs(atan2(z(2), z(1))) > 25*pi/180 || abs(z(3)) > 35*pi/180, return; end
        ok = true;
    catch
        ok = false;
    end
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