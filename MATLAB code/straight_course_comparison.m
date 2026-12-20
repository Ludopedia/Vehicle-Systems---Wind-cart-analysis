% straight_course_comparison.m — True steady-state (r = 0) Linear vs. Dugoff
%
% Uses 'trim_steer_straight' mode in windcart_steady_residual.m:
%   z_unknown = [u; v; delta_t], enforcing r = 0 (fixed course phi).
%
% Two analyses:
%   1) Performance polar V_max(phi) & required steer trim delta_t(phi) at v_tw = 8 m/s:
%      - Linear (rollover-limited)
%      - Dugoff on asphalt (mu = 0.75, rollover-limited)
%      - Dugoff on sand/salt (mu = 0.30, tyre-grip-limited)
%   2) Handling & counter-steer reversal sweep vs. lateral load transfer ratio
%      at phi = 90° (beam reach), fixed sail trim delta_s = 12°.

clear; clc; close all;

%% ================= Base Parameters (Validated Paper Setup) =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;     % front wheel/axle [N/rad]
p.Ca_r             = 3400;     % per rear wheel -> rear axle = 6800 N/rad
p.CoE_height       = 1.70;     % validated Table 1 CoE height above ground [m]
p.wheel_speed_unit = 'rev_s';  % validated Eq. (19) wheel speed convention
p.mu_r             = 0.0;      % set to ~0.015-0.025 to include rolling resistance

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');


%% ================= 1) Straight-Course Polar (v_tw = 8 m/s) =================
fprintf('======================================================================\n');
fprintf('1) Straight-Course Polar (r = 0) at v_tw = 8.0 m/s\n');
fprintf('   Comparing Linear vs. Dugoff (mu = 0.75 asphalt & mu = 0.30 sand)\n');
fprintf('======================================================================\n');

phi_sweep = 20:5:175;
ds_grid   = 0:0.5:45;

p_lin  = p;  p_lin.tyre_model  = 'linear';
p_asph = p;  p_asph.tyre_model = 'dugoff';  p_asph.mu = 0.75;
p_sand = p;  p_sand.tyre_model = 'dugoff';  p_sand.mu = 0.30;

N = numel(phi_sweep);
[V_lin,  dt_lin,  bt_lin,  ds_lin]  = deal(nan(1, N));
[V_asph, dt_asph, bt_asph, ds_asph] = deal(nan(1, N));
[V_sand, dt_sand, bt_sand, ds_sand] = deal(nan(1, N));

u_seed_lin  = 15;
u_seed_asph = 15;
u_seed_sand = 12;

fprintf('\n  %4s | %8s %7s | %8s %7s | %8s %7s\n', ...
    'phi', 'V_lin', 'dt_lin', 'V_dug75', 'dt_d75', 'V_dug30', 'dt_d30');
fprintf('  -----+------------------+------------------+------------------\n');

env = struct('v_tw', 8.0, 'phi', 0, 'delta_s', 0);

for k = 1:N
    env.phi = phi_sweep(k) * pi/180;

    [V_lin(k),  dt_lin(k),  bt_lin(k),  ds_lin(k),  u_seed_lin]  = ...
        best_trim_at_phi(p_lin,  env, ds_grid, u_seed_lin,  opts);

    [V_asph(k), dt_asph(k), bt_asph(k), ds_asph(k), u_seed_asph] = ...
        best_trim_at_phi(p_asph, env, ds_grid, u_seed_asph, opts);

    [V_sand(k), dt_sand(k), bt_sand(k), ds_sand(k), u_seed_sand] = ...
        best_trim_at_phi(p_sand, env, ds_grid, u_seed_sand, opts);

    fprintf('  %4d | %8.2f %+6.2f° | %8.2f %+6.2f° | %8.2f %+6.2f°\n', ...
        phi_sweep(k), V_lin(k), dt_lin(k), V_asph(k), dt_asph(k), V_sand(k), dt_sand(k));
end

[Vpk_L, iL] = max(V_lin);
[Vpk_A, iA] = max(V_asph);
[Vpk_S, iS] = max(V_sand);
fprintf('\n  Peak V_max (r = 0):\n');
fprintf('    Linear            : %6.2f m/s at phi = %3d° (delta_s = %4.1f°, delta_t = %+5.2f°)\n', ...
    Vpk_L, phi_sweep(iL), ds_lin(iL), dt_lin(iL));
fprintf('    Dugoff (mu = 0.75): %6.2f m/s at phi = %3d° (delta_s = %4.1f°, delta_t = %+5.2f°)\n', ...
    Vpk_A, phi_sweep(iA), ds_asph(iA), dt_asph(iA));
fprintf('    Dugoff (mu = 0.30): %6.2f m/s at phi = %3d° (delta_s = %4.1f°, delta_t = %+5.2f°)\n', ...
    Vpk_S, phi_sweep(iS), ds_sand(iS), dt_sand(iS));

% --- Plot 1: Polar V_max(phi) & Steering/Leeway Trim at V_max ---
figure('Color', 'w', 'Position', [70 80 1040 460]);

ax1 = subplot(1, 2, 1);
pos1 = ax1.Position;
delete(ax1);
pax = polaraxes('Position', pos1);
hold(pax, 'on');
pax.ThetaZeroLocation = 'top';
pax.ThetaDir          = 'clockwise';
pax.ThetaLim          = [0 180];
polarplot(pax, phi_sweep*pi/180, V_lin,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear (rollover-limited)');
polarplot(pax, phi_sweep*pi/180, V_asph, 'b--', 'LineWidth', 1.6, 'DisplayName', 'Dugoff \mu = 0.75 (asphalt)');
polarplot(pax, phi_sweep*pi/180, V_sand, 'r-.', 'LineWidth', 1.7, 'DisplayName', 'Dugoff \mu = 0.30 (sand)');
legend(pax, 'Location', 'southoutside');
title(pax, 'Straight-Course V_{max}(\phi) at v_{tw} = 8 m/s (r = 0)');

subplot(1, 2, 2);
hold on; grid on;
plot(phi_sweep, dt_lin,  'k-',  'LineWidth', 1.7, 'DisplayName', '\delta_t Linear');
plot(phi_sweep, dt_asph, 'b--', 'LineWidth', 1.6, 'DisplayName', '\delta_t Dugoff (\mu = 0.75)');
plot(phi_sweep, dt_sand, 'r-.', 'LineWidth', 1.6, 'DisplayName', '\delta_t Dugoff (\mu = 0.30)');
yline(0, 'k:', 'HandleVisibility', 'off');
xlabel('Course true wind angle \phi [°]');
ylabel('Required front steer angle \delta_t at V_{max} [°]');
xlim([20 175]);
legend('Location', 'best');
title('Steering Trim Required to Hold Straight Course at V_{max}');


%% ================= 2) Handling & Counter-Steer Reversal Sweep =================
fprintf('\n\n======================================================================\n');
fprintf('2) Handling Reversal Sweep (r = 0): phi = 90°, fixed delta_s = 12°\n');
fprintf('   Sweeping v_tw until rollover (mu=0.75) or tyre slide-out (mu=0.30)\n');
fprintf('======================================================================\n');

vtw_grid = linspace(2.0, 9.5, 65);
env_h = struct('v_tw', 0, 'phi', 90*pi/180, 'delta_s', 12*pi/180);

res_lin  = run_wind_sweep(p_lin,  env_h, vtw_grid, opts);
res_asph = run_wind_sweep(p_asph, env_h, vtw_grid, opts);
res_sand = run_wind_sweep(p_sand, env_h, vtw_grid, opts);

% --- Plot 2: Steer angle, Leeway, and Axle Slip vs. Load Transfer Ratio ---
figure('Color', 'w', 'Position', [100 120 1120 420]);

% (a) Front steer angle delta_t vs lateral load transfer ratio
subplot(1, 3, 1); hold on; grid on;
plot(res_lin.eta_roll,  res_lin.delta_t_deg,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear');
plot(res_asph.eta_roll, res_asph.delta_t_deg, 'b--', 'LineWidth', 1.7, 'DisplayName', 'Dugoff (\mu = 0.75)');
plot(res_sand.eta_roll, res_sand.delta_t_deg, 'r-.', 'LineWidth', 1.7, 'DisplayName', 'Dugoff (\mu = 0.30)');
yline(0, 'k:', 'HandleVisibility', 'off');
xline(1, 'k:', 'Rollover', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xlabel('Rear load transfer ratio \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel('Required steer angle \delta_t [°]');
xlim([0 1.05]);
legend('Location', 'best');
title('(a) Understeer \rightarrow Oversteer Trim Reversal');

% (b) Leeway angle beta vs lateral load transfer ratio
subplot(1, 3, 2); hold on; grid on;
plot(res_lin.eta_roll,  res_lin.beta_deg,  'k-',  'LineWidth', 1.8, 'DisplayName', 'Linear');
plot(res_asph.eta_roll, res_asph.beta_deg, 'b--', 'LineWidth', 1.7, 'DisplayName', 'Dugoff (\mu = 0.75)');
plot(res_sand.eta_roll, res_sand.beta_deg, 'r-.', 'LineWidth', 1.7, 'DisplayName', 'Dugoff (\mu = 0.30)');
xline(1, 'k:', 'HandleVisibility', 'off');
xlabel('Rear load transfer ratio \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel('Leeway / sideslip angle \beta [°]');
xlim([0 1.05]);
legend('Location', 'best');
title('(b) Vehicle Leeway Angle \beta');

% (c) Front vs Rear slip angle magnitude |alpha_f| and |alpha_r| (Asphalt Dugoff vs Linear)
subplot(1, 3, 3); hold on; grid on;
plot(res_lin.eta_roll,  abs(res_lin.af_deg),  'k-',  'LineWidth', 1.5, 'DisplayName', '|\alpha_f| Linear');
plot(res_lin.eta_roll,  abs(res_lin.ar_deg),  'k:',  'LineWidth', 1.5, 'DisplayName', '|\alpha_r| Linear');
plot(res_asph.eta_roll, abs(res_asph.af_deg), 'b-',  'LineWidth', 1.6, 'DisplayName', '|\alpha_f| Dugoff (0.75)');
plot(res_asph.eta_roll, abs(res_asph.ar_deg), 'b--', 'LineWidth', 1.8, 'DisplayName', '|\alpha_r| Dugoff (0.75)');
plot(res_sand.eta_roll, abs(res_sand.ar_deg), 'r-.', 'LineWidth', 1.7, 'DisplayName', '|\alpha_r| Dugoff (0.30)');
xline(1, 'k:', 'HandleVisibility', 'off');
xlabel('Rear load transfer ratio \DeltaF_{z,r} / (F_{z,r}/2) [-]');
ylabel('Tyre slip angle magnitude [°]');
xlim([0 1.05]);
legend('Location', 'northwest');
title('(c) Front vs. Rear Axle Slip Growth');


%% ================= Helper Functions =================

function [V_best, dt_best, bt_best, ds_best, u_seed_out] = ...
        best_trim_at_phi(p, env, ds_grid, u_seed_in, opts)

    V_best = NaN; dt_best = NaN; bt_best = NaN; ds_best = NaN;
    u_seed_out = u_seed_in;
    u_starts = unique([round(u_seed_in, 2), 10, 20, 30]);

    % Pass 1: coarse sweep (0.5° step)
    for ds_deg = ds_grid
        env.delta_s = ds_deg * pi/180;
        [z_fast, info_fast] = solve_straight_multistart(p, env, u_starts, opts);
        if ~isempty(z_fast) && ~info_fast.rolled_over
            V = hypot(z_fast(1), z_fast(2));
            if isnan(V_best) || V > V_best
                V_best = V; dt_best = z_fast(3)*180/pi;
                bt_best = atan2(z_fast(2), z_fast(1))*180/pi;
                ds_best = ds_deg; u_seed_out = z_fast(1);
            end
        end
    end

    % Pass 2: local refinement (0.02° step) right up to the rollover/grip boundary
    if isfinite(ds_best)
        ds_fine = max(0, ds_best - 0.5) : 0.02 : min(45, ds_best + 0.5);
        for ds_deg = ds_fine
            env.delta_s = ds_deg * pi/180;
            [z_fast, info_fast] = solve_straight_multistart(p, env, u_seed_out, opts);
            if ~isempty(z_fast) && ~info_fast.rolled_over
                V = hypot(z_fast(1), z_fast(2));
                if V > V_best
                    V_best = V; dt_best = z_fast(3)*180/pi;
                    bt_best = atan2(z_fast(2), z_fast(1))*180/pi;
                    ds_best = ds_deg; u_seed_out = z_fast(1);
                end
            end
        end
    end
end

function out = run_wind_sweep(p, env, vtw_grid, opts)
    M = numel(vtw_grid);
    [out.v_tw, out.V, out.delta_t_deg, out.beta_deg, ...
     out.eta_roll, out.af_deg, out.ar_deg] = deal(nan(1, M));

    z_prev = [];
    for i = 1:M
        env.v_tw = vtw_grid(i);
        if isempty(z_prev)
            u_list = [6, 12, 20];
            v_init = 0; dt_init = 0;
        else
            % Warm-start closely from previous wind step to track high-speed branch
            u_list  = [z_prev(1)*1.05, z_prev(1), 15];
            v_init  = z_prev(2);
            dt_init = z_prev(3);
        end

        [zf, inf_f] = solve_straight_multistart(p, env, u_list, opts, v_init, dt_init);
        if isempty(zf) || inf_f.rolled_over
            break; % reached rollover or lateral grip limit
        end

        z_prev              = zf;
        Fn_r_half           = 0.5 * (inf_f.Fn_raw(2) + inf_f.Fn_raw(3));
        out.v_tw(i)         = env.v_tw;
        out.V(i)            = hypot(zf(1), zf(2));
        out.delta_t_deg(i)  = zf(3) * 180/pi;
        out.beta_deg(i)     = atan2(zf(2), zf(1)) * 180/pi;
        out.eta_roll(i)     = abs(inf_f.delta_Fz) / Fn_r_half;
        out.af_deg(i)       = inf_f.alpha(1) * 180/pi;
        out.ar_deg(i)       = inf_f.alpha(2) * 180/pi; % alpha_rr == alpha_rl at r = 0
    end
end

function [z_fast, info_fast] = solve_straight_multistart(p, env, u_list, opts, v0, dt0)
    if nargin < 5, v0  = 0; end
    if nargin < 6, dt0 = 0; end

    z_all    = [];
    info_all = {};

    for k = 1:numel(u_list)
        z0 = [u_list(k); v0; dt0];
        try
            [z, ~, ex] = fsolve( ...
                @(z) windcart_steady_residual(z, p, env, 'trim_steer_straight'), ...
                z0, opts);
            [r_chk, info] = windcart_steady_residual(z, p, env, 'trim_steer_straight');

            if ex <= 0 || norm(r_chk) >= 1e-6,     continue; end
            if z(1) < 0.5,                         continue; end

            V    = hypot(z(1), z(2));
            beta = atan2(z(2), z(1));

            if V > 8 * env.v_tw + 10,              continue; end
            if abs(info.alpha_s) < 1e-3,           continue; end
            if abs(beta) > 25 * pi/180,            continue; end
            if abs(z(3)) > 35 * pi/180,            continue; end % realistic steering lock

            z_all    = [z_all; z(:)']; %#ok<AGROW>
            info_all{end+1} = info;   %#ok<AGROW>
        catch
            % skip non-convergent seed
        end
    end

    if ~isempty(z_all)
        [~, idx]  = max(z_all(:, 1));
        z_fast    = z_all(idx, :)';
        info_fast = info_all{idx};
    else
        z_fast    = [];
        info_fast = struct();
    end
end