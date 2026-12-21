% plot_sec5_handling_reversal.m — Section 5.1 Understeer-to-Oversteer Trim Reversal
% Sweeps wind intensity at phi = 90°, delta_s = 12° in constant-course mode (r = 0).
% Style-guide compliant: no internal titles, larger print fonts, tight padding.
% Exports strictly to ./Images/:
%   - fig_sec5_rev_steer.png
%   - fig_sec5_rev_beta.png
%   - fig_sec5_rev_slip.png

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

% Print rollover-limit values for direct verification against report text
print_limit_summary('Linear',             res_lin);
print_limit_summary('Dugoff (mu = 0.75)', res_asph);
print_limit_summary('Dugoff (mu = 0.30)', res_sand);

%% ================= Subfigure (a): Front Steer Angle delta_t =================
fig1 = figure('Color', 'w', 'Position', [70, 120, 430, 370]);
ax1  = axes(fig1, 'Units', 'normalized', 'Position', [0.16, 0.16, 0.80, 0.80], 'FontSize', 12);
hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');

plot(ax1, res_lin.eta,  res_lin.dt_deg,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear');
plot(ax1, res_asph.eta, res_asph.dt_deg, 'b--', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.75)');
plot(ax1, res_sand.eta, res_sand.dt_deg, 'r-.', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.30)');
yline(ax1, 0, 'k:', 'HandleVisibility', 'off');
xline(ax1, 1, 'k:', 'Rollover', 'LabelVerticalAlignment', 'bottom', ...
    'FontSize', 10.5, 'HandleVisibility', 'off');

dt_min = min([res_lin.dt_deg, res_asph.dt_deg, res_sand.dt_deg], [], 'omitnan');
xlim(ax1, [0, 1.06]);
ylim(ax1, [min(-3.8, floor(dt_min*10)/10 - 0.15), 0.35]);
xlabel(ax1, 'Load transfer \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel(ax1, 'Required steer angle \delta_t [°]');
legend(ax1, 'Location', 'southwest', 'FontSize', 10);

export_png(fig1, 'fig_sec5_rev_steer.png', dpi_out);

%% ================= Subfigure (b): Vehicle Leeway Angle beta =================
fig2 = figure('Color', 'w', 'Position', [520, 120, 430, 370]);
ax2  = axes(fig2, 'Units', 'normalized', 'Position', [0.16, 0.16, 0.80, 0.80], 'FontSize', 12);
hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');

plot(ax2, res_lin.eta,  res_lin.beta_deg,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear');
plot(ax2, res_asph.eta, res_asph.beta_deg, 'b--', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.75)');
plot(ax2, res_sand.eta, res_sand.beta_deg, 'r-.', 'LineWidth', 1.8, 'DisplayName', 'Dugoff (\mu = 0.30)');
xline(ax2, 1, 'k:', 'HandleVisibility', 'off');

beta_min = min([res_lin.beta_deg, res_asph.beta_deg, res_sand.beta_deg], [], 'omitnan');
xlim(ax2, [0, 1.06]);
ylim(ax2, [min(-5.8, floor(beta_min*10)/10 - 0.2), 0]);
xlabel(ax2, 'Load transfer \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel(ax2, 'Leeway angle \beta [°]');
legend(ax2, 'Location', 'southwest', 'FontSize', 10);

export_png(fig2, 'fig_sec5_rev_beta.png', dpi_out);

%% ================= Subfigure (c): Front vs. Rear Slip Magnitudes =================
fig3 = figure('Color', 'w', 'Position', [970, 120, 700, 370]);
ax3  = axes(fig3, 'Units', 'normalized', 'Position', [0.15, 0.16, 0.81, 0.80], 'FontSize', 12);
hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');

plot(ax3, res_lin.eta,  abs(res_lin.af_deg),  'k-',  'LineWidth', 1.5, 'DisplayName', '|\alpha_f| Linear');
plot(ax3, res_lin.eta,  abs(res_lin.ar_deg),  'k:',  'LineWidth', 1.7, 'DisplayName', '|\alpha_r| Linear');
plot(ax3, res_asph.eta, abs(res_asph.af_deg), 'b-',  'LineWidth', 1.5, 'DisplayName', '|\alpha_f| Dugoff (0.75)');
plot(ax3, res_asph.eta, abs(res_asph.ar_deg), 'b--', 'LineWidth', 1.9, 'DisplayName', '|\alpha_r| Dugoff (0.75)');
plot(ax3, res_sand.eta, abs(res_sand.af_deg), 'r-',  'LineWidth', 1.5, 'DisplayName', '|\alpha_f| Dugoff (0.30)');
plot(ax3, res_sand.eta, abs(res_sand.ar_deg), 'r-.', 'LineWidth', 1.9, 'DisplayName', '|\alpha_r| Dugoff (0.30)');
xline(ax3, 1, 'k:', 'HandleVisibility', 'off');

ar_max = max([abs(res_lin.ar_deg), abs(res_asph.ar_deg), abs(res_sand.ar_deg)], [], 'omitnan');
xlim(ax3, [0, 1.06]);
ylim(ax3, [0, max(6.0, ar_max * 1.08)]);
xlabel(ax3, 'Load transfer \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel(ax3, 'Tyre slip magnitude [°]');
legend(ax3, 'Location', 'northwest', 'FontSize', 9.2);

export_png(fig3, 'fig_sec5_rev_slip.png', dpi_out);


%% ================= Local Functions =================

function print_limit_summary(lbl, res)
    idx = find(isfinite(res.eta), 1, 'last');
    if isempty(idx), return; end
    fprintf('  %-20s at eta = %.3f: dt = %+6.2f°, beta = %+6.2f°, |af| = %.2f°, |ar| = %.2f°\n', ...
        lbl, res.eta(idx), res.dt_deg(idx), res.beta_deg(idx), abs(res.af_deg(idx)), abs(res.ar_deg(idx)));
end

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
    out_dir = fullfile(pwd, 'Images');
    if ~isfolder(out_dir), mkdir(out_dir); end
    fpath = fullfile(out_dir, fname);
    if exist('exportgraphics', 'file') == 2
        exportgraphics(fig, fpath, 'Resolution', dpi, 'Padding', 'tight');
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, fpath, '-dpng', sprintf('-r%d', dpi));
    end
    fprintf('Exported %s (%d DPI)\n', fpath, dpi);
end