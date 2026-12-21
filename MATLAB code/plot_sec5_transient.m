% plot_sec5_transient.m — Section 5.3 Open-Loop Transient Response (ode45)
% Compares Linear vs. Dugoff (mu = 0.75 & mu = 0.30) for the baseline understeered
% land-yacht (a = 1.05 m, b = 0.60 m) when steering is fixed at delta_t = 0°:
%   - Low wind (v_tw = 2.0 m/s, cf. Reina & Foglia Fig. 12: Linear == Dugoff, lee helm r > 0)
%   - High-load beam wind (~80% rear load transfer at delta_s = -12°: Linear yaws downwind r > 0,
%     while both Dugoff mu = 0.75 and mu = 0.30 reverse into upwind weather helm r < 0)
%
% Exports only to: ./Images/fig_sec5_transient_r.png and ./Images/fig_sec5_transient_path.png

clear; clc; close all;

%% ================= Quality Toggle =================
DRAFT_MODE = false;  % true: 150 DPI | false: 300 DPI
if DRAFT_MODE, dpi_out = 150; else, dpi_out = 300; end

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu_r             = 0.0;
p.xm               = 0.0;

p_lin  = p; p_lin.tyre_model  = 'linear';
p_asph = p; p_asph.tyre_model = 'dugoff'; p_asph.mu = 0.75;
p_sand = p; p_sand.tyre_model = 'dugoff'; p_sand.mu = 0.30;

opts_eq = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 80);
ode_opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-8);
tspan   = [0, 4.5];

%% ================= Trim Initial Conditions & Time Integration =================
tic;
% 1) Low-wind benchmark (v_tw = 2.0 m/s, delta_s = -10°, wind blowing toward +Y)
env_lo   = struct('v_tw', 2.0, 'phi', -90*pi/180, 'delta_s', -10*pi/180, 'delta_t', 0.0);
z_lo_lin = fsolve(@(z) windcart_steady_residual(z, p_lin,  env_lo, 'trim_steer_straight'), [9; 0; 0], opts_eq);
z_lo_dug = fsolve(@(z) windcart_steady_residual(z, p_asph, env_lo, 'trim_steer_straight'), z_lo_lin,  opts_eq);

in_lo = struct('delta_t', 0.0, 'delta_s', -10*pi/180, 'v_tw', 2.0, 'alpha_tw', -90*pi/180);
[tL_lo, XL_lo] = ode45(@(~,X) equations_of_motion(p_lin,  in_lo, X), tspan, [0; 0; 0; z_lo_lin(1); z_lo_lin(2); 0], ode_opt);
[tD_lo, XD_lo] = ode45(@(~,X) equations_of_motion(p_asph, in_lo, X), tspan, [0; 0; 0; z_lo_dug(1); z_lo_dug(2); 0], ode_opt);

% 2) High-load beam reach (delta_s = -12°, stepped smoothly to eta = 0.80 rear load transfer)
ds_hi = -12 * pi/180;
[vtw_hi, z_hi_lin, z_hi_asph, z_hi_sand] = find_highload_trim(p_lin, p_asph, p_sand, ds_hi, 0.80, opts_eq);

in_hi = struct('delta_t', 0.0, 'delta_s', ds_hi, 'v_tw', vtw_hi, 'alpha_tw', -90*pi/180);
[tL_hi, XL_hi] = ode45(@(~,X) equations_of_motion(p_lin,  in_hi, X), tspan, [0; 0; 0; z_hi_lin(1);  z_hi_lin(2);  0], ode_opt);
[tA_hi, XA_hi] = ode45(@(~,X) equations_of_motion(p_asph, in_hi, X), tspan, [0; 0; 0; z_hi_asph(1); z_hi_asph(2); 0], ode_opt);
[tS_hi, XS_hi] = ode45(@(~,X) equations_of_motion(p_sand, in_hi, X), tspan, [0; 0; 0; z_hi_sand(1); z_hi_sand(2); 0], ode_opt);

XA_hi = mask_rollover(XA_hi, p_asph, in_hi);
XS_hi = mask_rollover(XS_hi, p_sand, in_hi);
fprintf('Section 5.3 transient ode45 runs completed in %.2f s (high-load v_tw = %.2f m/s)\n', toc, vtw_hi);

%% ================= Subfigure (a): Yaw Rate r(t) =================
col_low = [0.20, 0.60, 0.25];

fig_r = figure('Color', 'w', 'Position', [80, 120, 700, 420]);
ax_r  = axes(fig_r, 'Units', 'normalized', 'Position', [0.15, 0.14, 0.80, 0.76]);
hold(ax_r, 'on'); grid(ax_r, 'on'); box(ax_r, 'on');
plot(ax_r, tL_lo, XL_lo(:,6), '-',  'Color', col_low,        'LineWidth', 1.6, 'DisplayName', 'Linear (v_{tw} = 2.0 m/s)');
plot(ax_r, tD_lo, XD_lo(:,6), ':',  'Color', [0.05 0.35 0.1], 'LineWidth', 2.0, 'DisplayName', 'Dugoff 0.75 (v_{tw} = 2.0 m/s)');
plot(ax_r, tL_hi, XL_hi(:,6), 'k-',  'LineWidth', 1.8, 'DisplayName', sprintf('Linear (v_{tw} = %.1f m/s)', vtw_hi));
plot(ax_r, tA_hi, XA_hi(:,6), 'b--', 'LineWidth', 1.8, 'DisplayName', sprintf('Dugoff \\mu = 0.75 (v_{tw} = %.1f m/s)', vtw_hi));
plot(ax_r, tS_hi, XS_hi(:,6), 'r-.', 'LineWidth', 1.8, 'DisplayName', sprintf('Dugoff \\mu = 0.30 (v_{tw} = %.1f m/s)', vtw_hi));
yline(ax_r, 0, 'k:', 'HandleVisibility', 'off');

% Safe span-based y-limits with bottom room for 'southeast' legend
all_r = [XL_lo(:,6); XD_lo(:,6); XL_hi(:,6); XA_hi(:,6); XS_hi(:,6)];
r_min = min(all_r, [], 'omitnan');
r_max = max(all_r, [], 'omitnan');
if ~isfinite(r_min) || ~isfinite(r_max) || r_max <= r_min
    r_min = -0.05; r_max = 0.03;
end
span_r = max(r_max - r_min, 1e-3);
xlim(ax_r, tspan);
ylim(ax_r, [r_min - 0.42*span_r, r_max + 0.14*span_r]);

xlabel(ax_r, 'Time t [s]');
ylabel(ax_r, 'Yaw rate r [rad/s]');
% title(ax_r, 'Open-Loop Yaw Rate Response (\delta_t = 0°)');
legend(ax_r, 'Location', 'southeast', 'FontSize', 8.2);

export_png(fig_r, 'fig_sec5_transient_r.png', dpi_out);

%% ================= Subfigure (b): Inertial Trajectory Y(X) =================
fig_p = figure('Color', 'w', 'Position', [660, 120, 700, 420]);
ax_p  = axes(fig_p, 'Units', 'normalized', 'Position', [0.14, 0.14, 0.81, 0.76]);
hold(ax_p, 'on'); grid(ax_p, 'on'); box(ax_p, 'on');
plot(ax_p, XL_lo(:,1), XL_lo(:,2), '-',  'Color', col_low,        'LineWidth', 1.6, 'DisplayName', 'Linear (v_{tw} = 2.0 m/s)');
plot(ax_p, XD_lo(:,1), XD_lo(:,2), ':',  'Color', [0.05 0.35 0.1], 'LineWidth', 2.0, 'DisplayName', 'Dugoff 0.75 (v_{tw} = 2.0 m/s)');
plot(ax_p, XL_hi(:,1), XL_hi(:,2), 'k-',  'LineWidth', 1.8, 'DisplayName', sprintf('Linear (v_{tw} = %.1f m/s)', vtw_hi));
plot(ax_p, XA_hi(:,1), XA_hi(:,2), 'b--', 'LineWidth', 1.8, 'DisplayName', sprintf('Dugoff \\mu = 0.75 (v_{tw} = %.1f m/s)', vtw_hi));
plot(ax_p, XS_hi(:,1), XS_hi(:,2), 'r-.', 'LineWidth', 1.8, 'DisplayName', sprintf('Dugoff \\mu = 0.30 (v_{tw} = %.1f m/s)', vtw_hi));
yline(ax_p, 0, 'k:', 'HandleVisibility', 'off');

all_y = [XL_lo(:,2); XD_lo(:,2); XL_hi(:,2); XA_hi(:,2); XS_hi(:,2)];
y_min = min(all_y, [], 'omitnan');
y_max = max(all_y, [], 'omitnan');
if ~isfinite(y_min) || ~isfinite(y_max) || y_max <= y_min
    y_min = -6; y_max = 6;
end
span_y = max(y_max - y_min, 0.5);
ylim(ax_p, [y_min - 0.06*span_y, y_max + 0.06*span_y]);

% Place true wind arrow (+Y) in the open upper-left quadrant, clear of 'southwest' legend
yl = ylim(ax_p); xl = xlim(ax_p);
xa = xl(1) + 0.14*(xl(2) - xl(1));
ya = max(0.15*yl(2), yl(2) - 0.34*span_y);
dy = 0.22 * span_y;
quiver(ax_p, xa, ya, 0, dy, 0, 'Color', [0.2 0.2 0.2], 'LineWidth', 1.7, ...
    'MaxHeadSize', 0.55, 'HandleVisibility', 'off');
text(ax_p, xa + 0.03*(xl(2)-xl(1)), ya + 0.5*dy, 'v_{tw}', 'FontWeight', 'bold', 'FontSize', 10);

xlabel(ax_p, 'Inertial longitudinal position X [m]');
ylabel(ax_p, 'Inertial lateral deviation Y [m]');
% title(ax_p, 'Inertial Trajectory Y(X) (\delta_t = 0°)');
legend(ax_p, 'Location', 'southwest', 'FontSize', 8.2);

export_png(fig_p, 'fig_sec5_transient_path.png', dpi_out);


%% ================= Local Functions =================

function [vtw_sel, zL, zA, zS] = find_highload_trim(p_lin, p_asph, p_sand, ds_rad, eta_target, opts)
    % Continuation from 2.0 m/s up to eta_target so all 3 models stay on the attached-flow branch
    v_grid = linspace(2.0, 9.0, 50);
    env    = struct('v_tw', 2.0, 'phi', -90*pi/180, 'delta_s', ds_rad, 'delta_t', 0.0);

    zL = [8; 0; 0]; zA = zL; zS = zL;
    vtw_sel = v_grid(1);

    for i = 1:numel(v_grid)
        env.v_tw = v_grid(i);
        if i > 1
            sc = v_grid(i) / v_grid(i-1);
            zL_try = [zL(1)*sc; zL(2); zL(3)];
            zA_try = [zA(1)*sc; zA(2); zA(3)];
            zS_try = [zS(1)*sc; zS(2); zS(3)];
        else
            zL_try = zL; zA_try = zA; zS_try = zS;
        end

        [zL_n, ~, exL] = fsolve(@(z) windcart_steady_residual(z, p_lin,  env, 'trim_steer_straight'), zL_try, opts);
        [zA_n, ~, exA] = fsolve(@(z) windcart_steady_residual(z, p_asph, env, 'trim_steer_straight'), zA_try, opts);
        [zS_n, ~, exS] = fsolve(@(z) windcart_steady_residual(z, p_sand, env, 'trim_steer_straight'), zS_try, opts);

        [~, infL] = windcart_steady_residual(zL_n, p_lin,  env, 'trim_steer_straight');
        [~, infA] = windcart_steady_residual(zA_n, p_asph, env, 'trim_steer_straight');
        [~, infS] = windcart_steady_residual(zS_n, p_sand, env, 'trim_steer_straight');

        if exL <= 0 || exA <= 0 || exS <= 0 || infL.rolled_over || infA.rolled_over || infS.rolled_over
            break;
        end

        zL = zL_n; zA = zA_n; zS = zS_n;
        vtw_sel = env.v_tw;

        eta_L = abs(infL.delta_Fz) / (0.5 * (infL.Fn_raw(2) + infL.Fn_raw(3)));
        if eta_L >= eta_target
            break;
        end
    end
end

function X_out = mask_rollover(X_in, p, inputs)
    X_out = X_in;
    for k = 1:size(X_in, 1)
        [~, info] = equations_of_motion(p, inputs, X_in(k, :)');
        if info.rolled_over
            X_out(k:end, :) = NaN;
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
        exportgraphics(fig, fpath, 'Resolution', dpi, 'Padding', 'loose');
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, fpath, '-dpng', sprintf('-r%d', dpi));
    end
    fprintf('Exported %s (%d DPI)\n', fpath, dpi);
end