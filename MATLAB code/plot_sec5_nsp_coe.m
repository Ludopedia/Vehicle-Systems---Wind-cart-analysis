% plot_sec5_nsp_coe.m — Section 5.2 CoG Sensitivity & CoE/NSP Shift (Separate Wide Figures)
% Style-guide compliant: no internal titles, readable print fonts, no \times in scalar units,
% and full [-0.30, 0.35] m CoE sweep without artificial lateral-acceleration clipping.

clear; clc; close all;

%% ================= Speed & Quality Toggle =================
DRAFT_MODE = false;  % true: fast preview (150 DPI) | false: report quality (300 DPI)
if DRAFT_MODE, dpi_out = 150; else, dpi_out = 300; end

%% ================= Base Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;     % rear axle = 6800 N/rad -> exact linear neutral a_N = 1.10 m
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu_r             = 0.0;

opts = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 80);

env_base = struct('v_tw', 2.0, 'phi', -90*pi/180, 'delta_s', -13.5*pi/180, 'delta_t', 0.0);

%% ================= 1. CoG Sweep (Fine High-Speed Resolution) =================
tic;
if DRAFT_MODE
    vtw_vec = [linspace(1.2, 5.0, 12), linspace(5.1, 8.2, 25)];
else
    vtw_vec = [linspace(1.2, 5.0, 22), linspace(5.03, 8.2, 110)];
end

a_US = 0.90;  % l_n = +0.20 m (Understeer)
a_N  = 1.10;  % l_n =  0.00 m (Neutral)
a_OS = 1.30;  % l_n = -0.20 m (Oversteer)

c_US_lin  = sweep_cog_speed(set_cog(p, a_US, 'linear', 0.75), env_base, vtw_vec, opts);
c_N_lin   = sweep_cog_speed(set_cog(p, a_N,  'linear', 0.75), env_base, vtw_vec, opts);
c_OS_lin  = sweep_cog_speed(set_cog(p, a_OS, 'linear', 0.75), env_base, vtw_vec, opts);

c_US_asph = sweep_cog_speed(set_cog(p, a_US, 'dugoff', 0.75), env_base, vtw_vec, opts);
c_N_asph  = sweep_cog_speed(set_cog(p, a_N,  'dugoff', 0.75), env_base, vtw_vec, opts);
c_US_sand = sweep_cog_speed(set_cog(p, a_US, 'dugoff', 0.30), env_base, vtw_vec, opts);
c_N_sand  = sweep_cog_speed(set_cog(p, a_N,  'dugoff', 0.30), env_base, vtw_vec, opts);

%% ================= 2. CoE Offset Sweep l_w (US a = 0.90 m, v_tw = 6.5 m/s) =================
if DRAFT_MODE, n_lw = 31; else, n_lw = 91; end
lw_vec = linspace(-0.30, 0.35, n_lw);

env_coe      = env_base;
env_coe.v_tw = 6.5;  % ~77% static rear load transfer on dry asphalt

r_lw_lin  = sweep_coe_from_center(set_cog(p, a_US, 'linear', 0.75), env_coe, lw_vec, opts);
r_lw_asph = sweep_coe_from_center(set_cog(p, a_US, 'dugoff', 0.75), env_coe, lw_vec, opts);
fprintf('Section 5.2 NSP/CoE sweeps computed in %.2f s\n', toc);

%% ================= Figure 1: Wide CoG Sensitivity vs. Speed =================
col_US = [0.00, 0.38, 0.80];
col_N  = [0.10, 0.10, 0.10];
col_OS = [0.85, 0.20, 0.10];

fig1 = figure('Color', 'w', 'Position', [80, 110, 760, 350]);
ax1  = axes(fig1, 'Units', 'normalized', 'Position', [0.10, 0.15, 0.88, 0.81], 'FontSize', 11);
hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');

plot(ax1, c_US_lin.V,  c_US_lin.r_FH  * 1e4, '-',  'Color', col_US, 'LineWidth', 1.7, 'DisplayName', 'US Linear (a = 0.90 m)');
plot(ax1, c_US_asph.V, c_US_asph.r_FH * 1e4, '--', 'Color', col_US, 'LineWidth', 1.8, 'DisplayName', 'US Dugoff (\mu = 0.75)');
plot(ax1, c_US_sand.V, c_US_sand.r_FH * 1e4, '-.', 'Color', col_US, 'LineWidth', 1.8, 'DisplayName', 'US Dugoff (\mu = 0.30)');

plot(ax1, c_N_lin.V,   c_N_lin.r_FH   * 1e4, '-',  'Color', col_N,  'LineWidth', 1.7, 'DisplayName', 'N Linear (a = 1.10 m)');
plot(ax1, c_N_asph.V,  c_N_asph.r_FH  * 1e4, '--', 'Color', col_N,  'LineWidth', 1.8, 'DisplayName', 'N Dugoff (\mu = 0.75)');
plot(ax1, c_N_sand.V,  c_N_sand.r_FH  * 1e4, '-.', 'Color', col_N,  'LineWidth', 1.8, 'DisplayName', 'N Dugoff (\mu = 0.30)');

plot(ax1, c_OS_lin.V,  c_OS_lin.r_FH  * 1e4, '-',  'Color', col_OS, 'LineWidth', 1.8, 'DisplayName', 'OS Linear / Dugoff (a = 1.30 m)');

mark_end(ax1, c_US_asph, col_US, 'Limit (rollover / spin-out)');
mark_end(ax1, c_US_sand, col_US, '');
mark_end(ax1, c_N_asph,  col_N,  '');
mark_end(ax1, c_N_sand,  col_N,  '');

yline(ax1, 0, 'k:', 'HandleVisibility', 'off');
xlim(ax1, [4, 27.5]); ylim(ax1, [-12, 4.2]);
xlabel(ax1, 'Vehicle speed V [m/s]');
ylabel(ax1, 'Normalized yaw rate r / F_H [10^{-4} rad/(s\cdotN)]');
legend(ax1, 'Location', 'southeast', 'NumColumns', 2, 'FontSize', 9.2);

export_png(fig1, 'fig_sec5_cog_speed.png', dpi_out);

%% ================= Figure 2: Wide CoE Offset & Effective NSP Shift =================
fig2 = figure('Color', 'w', 'Position', [120, 150, 760, 340]);
ax2  = axes(fig2, 'Units', 'normalized', 'Position', [0.10, 0.15, 0.88, 0.81], 'FontSize', 11);
hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');

plot(ax2, lw_vec, r_lw_lin,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear (l_n = +0.20 m)');
plot(ax2, lw_vec, r_lw_asph, 'b--', 'LineWidth', 1.9, 'DisplayName', 'Dugoff (\mu = 0.75, dry asphalt)');

yline(ax2, 0, 'k:', 'Neutral helm (r = 0)', 'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom', 'FontSize', 10, 'HandleVisibility', 'off');
xline(ax2, 0.20, 'k:', 'Linear NSP', 'LabelVerticalAlignment', 'bottom', ...
    'LabelHorizontalAlignment', 'left', 'FontSize', 10, 'HandleVisibility', 'off');

xlim(ax2, [-0.30, 0.35]);
xlabel(ax2, 'CoE distance behind CoG, l_w = -x_m [m]');
ylabel(ax2, 'Steady-state yaw rate r [rad/s]');
legend(ax2, 'Location', 'northeast', 'FontSize', 10);

export_png(fig2, 'fig_sec5_coe_shift.png', dpi_out);


%% ================= Local Functions =================

function mark_end(ax, c, col, lbl)
    idx = find(isfinite(c.r_FH), 1, 'last');
    if isempty(idx), return; end
    if isempty(lbl)
        plot(ax, c.V(idx), c.r_FH(idx)*1e4, 'x', 'Color', col, 'MarkerSize', 7.5, ...
            'LineWidth', 1.7, 'HandleVisibility', 'off');
    else
        plot(ax, c.V(idx), c.r_FH(idx)*1e4, 'x', 'Color', col, 'MarkerSize', 7.5, ...
            'LineWidth', 1.7, 'DisplayName', lbl);
    end
end

function p2 = set_cog(p, a_val, model, mu_val)
    p2            = p;
    p2.a          = a_val;
    p2.b          = p.L - a_val;
    p2.xm         = 0.0;
    p2.tyre_model = model;
    p2.mu         = mu_val;
end

function out = sweep_cog_speed(p, env, vtw_vec, opts)
    M = numel(vtw_vec);
    [out.V, out.r_FH] = deal(nan(1, M));
    z_prev = [];

    for i = 1:M
        env.v_tw = vtw_vec(i);
        if isempty(z_prev)
            u_est = abs(env.v_tw * sin(env.phi)) / tan(abs(env.delta_s) + 3.5*pi/180);
            z_try = [max(3.0, u_est); 0; 0];
        else
            z_try = [z_prev(1) * (vtw_vec(i)/vtw_vec(i-1)); z_prev(2); z_prev(3)];
        end

        [z, ~, ex]    = fsolve(@(z) windcart_steady_residual(z, p, env, 'fixed_steer'), z_try, opts);
        [r_chk, info] = windcart_steady_residual(z, p, env, 'fixed_steer');
        if ex <= 0 || norm(r_chk) >= 1e-6 || info.rolled_over, break; end
        if abs(z(1) * z(3)) > 3.5 || abs(info.alpha_s) > 15*pi/180, break; end
        if ~isempty(z_prev) && abs(z(1) - z_prev(1)) > 2.5, break; end

        z_prev      = z;
        FH          = info.F_sail(2);
        out.V(i)    = hypot(z(1), z(2));
        out.r_FH(i) = z(3) / FH;
    end
end

function r_arr = sweep_coe_from_center(p, env, lw_vec, opts)
    M     = numel(lw_vec);
    r_arr = nan(1, M);
    [~, i0] = min(abs(lw_vec));

    u_est = abs(env.v_tw * sin(env.phi)) / tan(abs(env.delta_s) + 3.5*pi/180);
    p.xm  = -lw_vec(i0);
    [z0, ~, ex0] = fsolve(@(z) windcart_steady_residual(z, p, env, 'fixed_steer'), [max(10, u_est); 0; 0], opts);
    if ex0 <= 0, return; end

    z_seed = z0;
    for i = i0:M
        p.xm = -lw_vec(i);
        [z, ~, ex]    = fsolve(@(z) windcart_steady_residual(z, p, env, 'fixed_steer'), z_seed, opts);
        [r_chk, info] = windcart_steady_residual(z, p, env, 'fixed_steer');
        if ex > 0 && norm(r_chk) < 1e-6 && ~info.rolled_over && abs(z(1)*z(3)) < 8.0
            r_arr(i) = z(3); z_seed = z;
        else
            break;
        end
    end

    z_seed = z0;
    for i = (i0 - 1):-1:1
        p.xm = -lw_vec(i);
        [z, ~, ex]    = fsolve(@(z) windcart_steady_residual(z, p, env, 'fixed_steer'), z_seed, opts);
        [r_chk, info] = windcart_steady_residual(z, p, env, 'fixed_steer');
        if ex > 0 && norm(r_chk) < 1e-6 && ~info.rolled_over && abs(z(1)*z(3)) < 8.0
            r_arr(i) = z(3); z_seed = z;
        else
            break;
        end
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