% sec4_trim_and_surfaces.m — Section 4.1 & 4.2 Polars at v_tw = 8 m/s
%
% Shares the v_tw = 8 m/s constant-course sweeps across two report figures:
%   1) fig_sec4_fixed_vs_straight.png : Fixed-steer (delta_t = 0°) vs. Constant-course (r = 0),
%                                       inner-wheel load margin, and speed recovery.
%   2) fig_sec4_surface_polars.png    : Multi-surface constant-course V_max(phi) and smooth
%                                       front steering trim delta_t(phi) (Linear vs. mu = 0.75, 0.30, 0.20).

clear; clc; close all;

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu_r             = 0.0;

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');

p_lin  = p; p_lin.tyre_model  = 'linear';
p_asph = p; p_asph.tyre_model = 'dugoff'; p_asph.mu = 0.75; % dry asphalt
p_sand = p; p_sand.tyre_model = 'dugoff'; p_sand.mu = 0.30; % hard wet sand
p_salt = p; p_salt.tyre_model = 'dugoff'; p_salt.mu = 0.20; % slick salt / ice

phi_sweep = 20:2.5:175;
ds_grid   = 0:0.5:45;

%% ================= Run Polar Sweeps (v_tw = 8.0 m/s) =================
fprintf('Running v_tw = 8.0 m/s polar sweeps (6 configurations)...\n');

fprintf('  [1/6] Linear (fixed_steer, delta_t = 0°)...\n');
res_lin_fix  = sweep_polar(p_lin,  8.0, phi_sweep, ds_grid, opts, 'fixed_steer');

fprintf('  [2/6] Dugoff mu = 0.75 (fixed_steer, delta_t = 0°)...\n');
res_asph_fix = sweep_polar(p_asph, 8.0, phi_sweep, ds_grid, opts, 'fixed_steer');

fprintf('  [3/6] Linear (trim_steer_straight, r = 0)...\n');
res_lin_str  = sweep_polar(p_lin,  8.0, phi_sweep, ds_grid, opts, 'trim_steer_straight');

fprintf('  [4/6] Dugoff mu = 0.75 asphalt (trim_steer_straight, r = 0)...\n');
res_asph_str = sweep_polar(p_asph, 8.0, phi_sweep, ds_grid, opts, 'trim_steer_straight');

fprintf('  [5/6] Dugoff mu = 0.30 wet sand (trim_steer_straight, r = 0)...\n');
res_sand_str = sweep_polar(p_sand, 8.0, phi_sweep, ds_grid, opts, 'trim_steer_straight');

fprintf('  [6/6] Dugoff mu = 0.20 salt/ice (trim_steer_straight, r = 0)...\n');
res_salt_str = sweep_polar(p_salt, 8.0, phi_sweep, ds_grid, opts, 'trim_steer_straight');

col_lin  = [0.10, 0.10, 0.10];
col_asph = [0.00, 0.38, 0.80];
col_sand = [0.85, 0.20, 0.10];
col_salt = [0.55, 0.15, 0.65];

%% ================= Figure 1: Fixed-Steer vs. Constant-Course (Sec. 4.1) =================
fig1 = figure('Color', 'w', 'Position', [60, 80, 1080, 480]);

ax_p = subplot(1, 2, 1); pos_p = ax_p.Position; delete(ax_p);
pax1 = polaraxes('Position', pos_p); hold(pax1, 'on');
pax1.ThetaZeroLocation = 'top';
pax1.ThetaDir          = 'clockwise';
pax1.ThetaLim          = [0 180];
rlim(pax1, [0 34]);
polarplot(pax1, phi_sweep*pi/180, res_lin_str.V,  '-',  'Color', col_lin,  'LineWidth', 1.9, ...
    'DisplayName', 'Linear (r = 0, straight course)');
polarplot(pax1, phi_sweep*pi/180, res_lin_fix.V,  ':',  'Color', [0.45 0.45 0.45], 'LineWidth', 1.6, ...
    'DisplayName', 'Linear (\delta_t = 0°, open-loop)');
polarplot(pax1, phi_sweep*pi/180, res_asph_str.V, '--', 'Color', col_asph, 'LineWidth', 1.8, ...
    'DisplayName', 'Dugoff \mu = 0.75 (r = 0, straight course)');
polarplot(pax1, phi_sweep*pi/180, res_asph_fix.V, '-.', 'Color', col_sand, 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (\delta_t = 0°, open-loop)');
legend(pax1, 'Location', 'southoutside', 'FontSize', 8.6);
title(pax1, '(a) Open-Loop (\delta_t = 0°) vs. Constant-Course (r = 0) V_{max}(\phi)');

subplot(2, 2, 2); hold on; grid on; box on;
plot(phi_sweep, res_lin_str.Fn_rl,  '-',  'Color', col_lin,  'LineWidth', 1.6, ...
    'DisplayName', 'Linear (r = 0)');
plot(phi_sweep, res_asph_str.Fn_rl, '--', 'Color', col_asph, 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (r = 0)');
plot(phi_sweep, res_asph_fix.Fn_rl, '-.', 'Color', col_sand, 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (\delta_t = 0°)');
xlim([20 175]);
ylabel('Inner load F_{z,rl} at V_{max} [N]');
title('(b) Remaining Inner-Wheel Load Margin at V_{max}');
legend('Location', 'northwest', 'FontSize', 8.4);

subplot(2, 2, 4); hold on; grid on; box on;
plot(phi_sweep, res_lin_str.V  - res_lin_fix.V,  '-',  'Color', col_lin,  'LineWidth', 1.7, ...
    'DisplayName', 'Linear: V(r=0) - V(\delta_t=0°)');
plot(phi_sweep, res_asph_str.V - res_asph_fix.V, '--', 'Color', col_asph, 'LineWidth', 1.8, ...
    'DisplayName', 'Dugoff \mu = 0.75: V(r=0) - V(\delta_t=0°)');
yline(0, 'k:', 'HandleVisibility', 'off');
xlim([20 175]);
xlabel('Course true wind angle \phi [°]');
ylabel('\DeltaV_{max} [m/s]');
title('(c) Speed Gain from Counter-Steering to Hold Straight Course');
legend('Location', 'south', 'FontSize', 8.4);

save_fig_png(fig1, 'fig_sec4_fixed_vs_straight.png');


%% ================= Figure 2: Multi-Surface Polars & Steer Trim (Sec. 4.2) =================
fig2 = figure('Color', 'w', 'Position', [90, 110, 1080, 470]);

ax_s = subplot(1, 2, 1); pos_s = ax_s.Position; delete(ax_s);
pax2 = polaraxes('Position', pos_s); hold(pax2, 'on');
pax2.ThetaZeroLocation = 'top';
pax2.ThetaDir          = 'clockwise';
pax2.ThetaLim          = [0 180];
rlim(pax2, [0 34]);
polarplot(pax2, phi_sweep*pi/180, res_lin_str.V,  '-',  'Color', col_lin,  'LineWidth', 1.9, ...
    'DisplayName', 'Linear (rollover-limited)');
polarplot(pax2, phi_sweep*pi/180, res_asph_str.V, '--', 'Color', col_asph, 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (dry asphalt)');
polarplot(pax2, phi_sweep*pi/180, res_sand_str.V, '-.', 'Color', col_sand, 'LineWidth', 1.8, ...
    'DisplayName', 'Dugoff \mu = 0.30 (wet sand)');
polarplot(pax2, phi_sweep*pi/180, res_salt_str.V, ':',  'Color', col_salt, 'LineWidth', 2.0, ...
    'DisplayName', 'Dugoff \mu = 0.20 (salt / ice)');
legend(pax2, 'Location', 'southoutside', 'FontSize', 8.8);
title(pax2, '(a) Constant-Course V_{max}(\phi) at v_{tw} = 8 m/s (r = 0)');

subplot(1, 2, 2); hold on; grid on; box on;
plot(phi_sweep, res_lin_str.delta_t,  '-',  'Color', col_lin,  'LineWidth', 1.8, ...
    'DisplayName', '\delta_t Linear');
plot(phi_sweep, res_asph_str.delta_t, '--', 'Color', col_asph, 'LineWidth', 1.7, ...
    'DisplayName', '\delta_t Dugoff (\mu = 0.75, asphalt)');
plot(phi_sweep, res_sand_str.delta_t, '-.', 'Color', col_sand, 'LineWidth', 1.8, ...
    'DisplayName', '\delta_t Dugoff (\mu = 0.30, wet sand)');
plot(phi_sweep, res_salt_str.delta_t, ':',  'Color', col_salt, 'LineWidth', 2.0, ...
    'DisplayName', '\delta_t Dugoff (\mu = 0.20, salt / ice)');
yline(0, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
xlim([20 175]);
xlabel('Course true wind angle \phi [°]');
ylabel('Required front steer angle \delta_t at V_{max} [°]');
title('(b) Front Steering Trim Required to Hold Straight Course at V_{max}');
legend('Location', 'southwest', 'FontSize', 8.8);

save_fig_png(fig2, 'fig_sec4_surface_polars.png');


%% ================= Local Helper Functions =================

function out = sweep_polar(p, v_tw, phi_sweep, ds_grid, opts, mode)
    N = numel(phi_sweep);
    [out.V, out.ds, out.beta, out.z3, out.Fn_rl, out.delta_t] = deal(nan(1, N));
    env = struct('v_tw', v_tw, 'phi', 0.0, 'delta_s', 0.0, 'delta_t', 0.0);
    u_seed = 1.8 * v_tw;

    for k = 1:N
        env.phi = phi_sweep(k) * pi/180;
        [V_b, z_b, inf_b, ds_b, u_seed] = ...
            best_sail_trim_full(p, env, ds_grid, u_seed, opts, mode, true);
        if ~isempty(z_b)
            out.V(k)     = V_b;
            out.ds(k)    = ds_b;
            out.beta(k)  = atan2(z_b(2), z_b(1)) * 180/pi;
            out.z3(k)    = z_b(3);
            out.Fn_rl(k) = inf_b.Fn_raw(3);
            if strcmp(mode, 'trim_steer_straight')
                out.delta_t(k) = z_b(3) * 180/pi;
            else
                out.delta_t(k) = 0.0;
            end
        end
    end
end

function [V_best, z_best, info_best, ds_best, u_seed_out] = ...
        best_sail_trim_full(p, env, ds_grid, u_seed_in, opts, mode, enforce_rollover)

    Ng = numel(ds_grid);
    V_arr = nan(1, Ng); valid = false(1, Ng);
    z_cell = cell(1, Ng); info_cell = cell(1, Ng);

    u_warm = u_seed_in;
    base_u = [1.2*env.v_tw, 2.4*env.v_tw, 3.8*env.v_tw];

    for i = Ng:-1:1
        env.delta_s = ds_grid(i) * pi/180;
        u_try = unique([round(u_warm, 2), base_u], 'stable');
        [zf, inf_f] = solve_multi_u(p, env, u_try, opts, mode, enforce_rollover);
        if ~isempty(zf)
            valid(i)     = true;
            V_arr(i)     = hypot(zf(1), zf(2));
            z_cell{i}    = zf;
            info_cell{i} = inf_f;
            u_warm       = zf(1);
        end
    end

    if ~any(valid)
        V_best = NaN; z_best = []; info_best = struct(); ds_best = NaN; u_seed_out = u_seed_in;
        return;
    end

    [~, ib]   = max(V_arr);
    ds_best   = ds_grid(ib);
    z_best    = z_cell{ib};
    info_best = info_cell{ib};
    V_best    = V_arr(ib);

    ds_fine = max(0, ds_best - 0.6) : 0.02 : min(max(ds_grid), ds_best + 0.6);
    Nf = numel(ds_fine);
    Vf = nan(1, Nf); val_f = false(1, Nf); zf_c = cell(1, Nf); inf_c = cell(1, Nf);

    for j = 1:Nf
        env.delta_s = ds_fine(j) * pi/180;
        [zj, infj, ok] = solve_seed(p, env, z_best, opts, mode, enforce_rollover);
        if ~ok
            [zj, infj] = solve_multi_u(p, env, [z_best(1), 2.4*env.v_tw], opts, mode, enforce_rollover);
            ok = ~isempty(zj);
        end
        if ok && abs(zj(1) - z_best(1)) < 4.0
            val_f(j) = true; Vf(j) = hypot(zj(1), zj(2));
            zf_c{j} = zj; inf_c{j} = infj;
        end
    end

    if any(val_f)
        [V_best, jb] = max(Vf);
        ds_best = ds_fine(jb); z_best = zf_c{jb}; info_best = inf_c{jb};

        if jb > 1 && ~val_f(jb - 1)
            ds_fail = ds_fine(jb - 1); ds_ok = ds_best; z_ok = z_best; inf_ok = info_best;
            for b = 1:10
                ds_mid = 0.5 * (ds_fail + ds_ok);
                env.delta_s = ds_mid * pi/180;
                [zm, infm, okm] = solve_seed(p, env, z_ok, opts, mode, enforce_rollover);
                if okm && abs(zm(1) - z_ok(1)) < 2.0 && hypot(zm(1), zm(2)) >= hypot(z_ok(1), z_ok(2)) - 1e-3
                    ds_ok = ds_mid; z_ok = zm; inf_ok = infm;
                else
                    ds_fail = ds_mid;
                end
            end
            ds_best = ds_ok; z_best = z_ok; info_best = inf_ok; V_best = hypot(z_ok(1), z_ok(2));
        elseif jb > 1 && jb < Nf && val_f(jb - 1) && val_f(jb + 1)
            denom = Vf(jb - 1) - 2*Vf(jb) + Vf(jb + 1);
            if denom < -1e-10
                off = max(-1, min(1, 0.5 * (Vf(jb - 1) - Vf(jb + 1)) / denom));
                ds_v = ds_fine(jb) + off * 0.02;
                env.delta_s = ds_v * pi/180;
                [zv, infv, okv] = solve_seed(p, env, z_best, opts, mode, enforce_rollover);
                if okv && hypot(zv(1), zv(2)) > V_best
                    ds_best = ds_v; z_best = zv; info_best = infv; V_best = hypot(zv(1), zv(2));
                end
            end
        end
    end
    u_seed_out = z_best(1);
end

function [z_fast, info_fast] = solve_multi_u(p, env, u_list, opts, mode, enforce_rollover)
    z_best = []; info_best = struct(); u_max = -inf;
    for k = 1:numel(u_list)
        [z, info, ok] = solve_seed(p, env, [u_list(k); 0; 0], opts, mode, enforce_rollover);
        if ok && z(1) > u_max
            u_max = z(1); z_best = z; info_best = info;
        end
    end
    z_fast = z_best; info_fast = info_best;
end

function [z, info, ok] = solve_seed(p, env, z0, opts, mode, enforce_rollover)
    ok = false; z = []; info = struct();
    try
        [z, ~, ex] = fsolve(@(z) windcart_steady_residual(z, p, env, mode), z0, opts);
        [r_chk, info] = windcart_steady_residual(z, p, env, mode);
        if ex <= 0 || norm(r_chk) >= 1e-6,         return; end
        if enforce_rollover && info.rolled_over,   return; end
        if z(1) < 0.5,                             return; end

        V    = hypot(z(1), z(2));
        beta = atan2(z(2), z(1));
        if V > 8 * env.v_tw + 15,                  return; end
        if abs(info.alpha_s) < 5e-4,               return; end
        if abs(beta) > 25 * pi/180,                return; end

        if strcmp(mode, 'fixed_steer')
            if enforce_rollover && abs(z(1) * z(3)) > 3.0, return; end
        else
            if abs(z(3)) > 35 * pi/180,            return; end
        end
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