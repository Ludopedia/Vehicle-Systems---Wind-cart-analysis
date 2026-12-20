% sec4_multiwind_polars.m — Section 4.2 Multi-Wind Envelopes (cf. Reina & Foglia Fig. 9)
%
% Evaluates constant-course (r = 0) V_max(phi) across v_tw = [5, 8, 12, 16] m/s:
%   (a) High-friction dry asphalt (Dugoff mu = 0.75, rollover-limited)
%   (b) Low-friction wet sand     (Dugoff mu = 0.30, rear-saturation-limited)
%
% Exports: fig_sec4_multiwind_fig9.png

clear; clc; close all;

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu_r             = 0.0;
p.tyre_model       = 'dugoff';

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');

vtw_list  = [5, 8, 12, 16];
phi_sweep = 20:5:175;
ds_grid   = 0:1.0:80; % wide trim range for high-wind broad reaches

Nw = numel(vtw_list);
Np = numel(phi_sweep);
V_asph = nan(Nw, Np);
V_sand = nan(Nw, Np);

p_asph = p; p_asph.mu = 0.75;
p_sand = p; p_sand.mu = 0.30;

for w = 1:Nw
    vtw = vtw_list(w);
    fprintf('Sweeping v_tw = %2d m/s (asphalt mu=0.75 & wet sand mu=0.30)...\n', vtw);
    V_asph(w, :) = run_wind_polar(p_asph, vtw, phi_sweep, ds_grid, opts);
    V_sand(w, :) = run_wind_polar(p_sand, vtw, phi_sweep, ds_grid, opts);
end

%% ================= Plot Side-by-Side Polars =================
styles = {'-', '--', ':', '-.'};
colors = {
    [0.10, 0.10, 0.10]
    [0.00, 0.38, 0.80]
    [0.10, 0.60, 0.25]
    [0.85, 0.20, 0.10]
};

fig = figure('Color', 'w', 'Position', [70, 90, 1020, 500]);

% --- Panel (a): Dry Asphalt (mu = 0.75) ---
ax1 = subplot(1, 2, 1); pos1 = ax1.Position; delete(ax1);
pax1 = polaraxes('Position', pos1); hold(pax1, 'on');
pax1.ThetaZeroLocation = 'top';
pax1.ThetaDir          = 'clockwise';
pax1.ThetaLim          = [0 180];
rlim(pax1, [0 42]);
for w = 1:Nw
    polarplot(pax1, phi_sweep*pi/180, V_asph(w, :), styles{w}, ...
        'Color', colors{w}, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('v_{tw} = %d m/s', vtw_list(w)));
end
legend(pax1, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 8.8);
title(pax1, '(a) Dry Asphalt (Dugoff \mu = 0.75, r = 0)');

% --- Panel (b): Wet Sand (mu = 0.30) ---
ax2 = subplot(1, 2, 2); pos2 = ax2.Position; delete(ax2);
pax2 = polaraxes('Position', pos2); hold(pax2, 'on');
pax2.ThetaZeroLocation = 'top';
pax2.ThetaDir          = 'clockwise';
pax2.ThetaLim          = [0 180];
rlim(pax2, [0 42]);
for w = 1:Nw
    polarplot(pax2, phi_sweep*pi/180, V_sand(w, :), styles{w}, ...
        'Color', colors{w}, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('v_{tw} = %d m/s', vtw_list(w)));
end
legend(pax2, 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 8.8);
title(pax2, '(b) Wet Sand (Dugoff \mu = 0.30, r = 0)');

save_fig_png(fig, 'fig_sec4_multiwind_fig9.png');


%% ================= Local Helper Functions =================

function V_row = run_wind_polar(p, v_tw, phi_sweep, ds_grid, opts)
    Np = numel(phi_sweep);
    V_row = nan(1, Np);
    env = struct('v_tw', v_tw, 'phi', 0.0, 'delta_s', 0.0, 'delta_t', 0.0);
    u_seed = 1.6 * v_tw;

    for k = 1:Np
        env.phi = phi_sweep(k) * pi/180;
        [V_row(k), u_seed] = best_trim_speed(p, env, ds_grid, u_seed, opts);
    end
end

function [V_best, u_seed_out] = best_trim_speed(p, env, ds_grid, u_seed_in, opts)
    Ng = numel(ds_grid);
    V_arr = nan(1, Ng); valid = false(1, Ng); z_cell = cell(1, Ng);
    u_warm = u_seed_in;
    base_u = [1.1*env.v_tw, 2.0*env.v_tw, 3.2*env.v_tw];

    for i = Ng:-1:1
        env.delta_s = ds_grid(i) * pi/180;
        u_try = unique([round(u_warm, 2), base_u], 'stable');
        zf = solve_multi_u(p, env, u_try, opts);
        if ~isempty(zf)
            valid(i) = true; V_arr(i) = hypot(zf(1), zf(2));
            z_cell{i} = zf; u_warm = zf(1);
        end
    end

    if ~any(valid)
        V_best = NaN; u_seed_out = u_seed_in; return;
    end

    [V_best, ib] = max(V_arr);
    ds_best = ds_grid(ib); z_best = z_cell{ib};

    ds_fine = max(0, ds_best - 1.0) : 0.05 : min(max(ds_grid), ds_best + 1.0);
    for j = 1:numel(ds_fine)
        env.delta_s = ds_fine(j) * pi/180;
        [zj, ok] = solve_seed(p, env, z_best, opts);
        if ok && abs(zj(1) - z_best(1)) < 5.0
            Vj = hypot(zj(1), zj(2));
            if Vj > V_best
                V_best = Vj; z_best = zj;
            end
        end
    end
    u_seed_out = z_best(1);
end

function z_fast = solve_multi_u(p, env, u_list, opts)
    z_fast = []; u_max = -inf;
    for k = 1:numel(u_list)
        [z, ok] = solve_seed(p, env, [u_list(k); 0; 0], opts);
        if ok && z(1) > u_max
            u_max = z(1); z_fast = z;
        end
    end
end

function [z, ok] = solve_seed(p, env, z0, opts)
    ok = false; z = [];
    try
        [z, ~, ex] = fsolve(@(z) windcart_steady_residual(z, p, env, 'trim_steer_straight'), z0, opts);
        [r_chk, info] = windcart_steady_residual(z, p, env, 'trim_steer_straight');
        if ex <= 0 || norm(r_chk) >= 1e-6 || info.rolled_over, return; end
        if z(1) < 0.5, return; end
        V = hypot(z(1), z(2)); beta = atan2(z(2), z(1));
        if V > 8 * env.v_tw + 15 || abs(info.alpha_s) < 5e-4, return; end
        if abs(beta) > 25 * pi/180 || abs(z(3)) > 35 * pi/180, return; end
        ok = true;
    catch
        ok = false;
    end
end

function save_fig_png(fig, filename)
    drawnow;
    if exist('exportgraphics', 'file') == 2
        exportgraphics(fig, filename, 'Resolution', 300);
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, filename, '-dpng', '-r300');
    end
    fprintf('  -> Exported %s (300 DPI)\n', filename);
end