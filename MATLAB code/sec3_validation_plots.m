% sec3_validation_plots.m — Section 3 Baseline Validation Figures (delta_t = 0°)
%
% Generates and exports:
%   1) fig_sec3_benchmark_31.png : (a) Scaled velocity triangle at phi = 40° (cf. Fig. 6)
%                                  (b) Multi-equilibrium thrust vs. drag balance (phi = 40° & 60°)
%   2) fig_sec3_polar_fig8.png   : Fig. 8(a) V_max(phi) and Fig. 8(b) delta_s^opt, alpha_aw
%                                  with Reina & Foglia (2019) reference markers.

clear; clc; close all;

%% ================= Validated Baseline Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';
p.mu               = 0.75;
p.mu_r             = 0.0;

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');

col_lin  = [0.10, 0.10, 0.10];
col_dug  = [0.00, 0.38, 0.80];
col_60   = [0.82, 0.18, 0.12];

%% ================= 1) Section 3.1 Benchmark Figure =================
fprintf('Computing Section 3.1 single-point & force-balance curves...\n');

env40 = struct('v_tw', 5.0, 'phi', 40*pi/180, 'delta_s', 5*pi/180, 'delta_t', 0.0);
env60 = struct('v_tw', 5.0, 'phi', 60*pi/180, 'delta_s', 5*pi/180, 'delta_t', 0.0);

p_lin = p; p_lin.tyre_model = 'linear';
p_dug = p; p_dug.tyre_model = 'dugoff';

[zL40_fast, allL40, infoL40] = solve_multistart_fixed(p_lin, env40, [3; 8; 15; 22], opts, false);
[zD40_fast, ~,      infoD40] = solve_multistart_fixed(p_dug, env40, [3; 8; 15; 22], opts, false);
[zL60_fast, allL60, ~]       = solve_multistart_fixed(p_lin, env60, [5; 12; 20; 26], opts, false);

% Sweep forward speed u to trace 1D longitudinal force equilibrium (with dv/dt = dr/dt = 0)
u_vec = linspace(1.2, 26.0, 140);
[Fprop40, Fdrag40, Fn_rl40] = trace_longitudinal_balance(u_vec, p_lin, env40, opts);
[Fprop60, Fdrag60, Fn_rl60] = trace_longitudinal_balance(u_vec, p_lin, env60, opts);

fig1 = figure('Color', 'w', 'Position', [70, 90, 1080, 440]);

% --- Panel (a): Scaled Velocity Triangle (cf. Reina & Foglia Fig. 6) ---
subplot(1, 2, 1); hold on; grid on; box on;
phi40 = env40.phi;
vtw   = env40.v_tw;
C_pt  = [-vtw * cos(phi40), -vtw * sin(phi40)]; % tail of v_tw
A_pt  = [0, 0];                                 % tail of V / tip of v_tw

VL = hypot(zL40_fast(1), zL40_fast(2));
VD = hypot(zD40_fast(1), zD40_fast(2));
BL_pt = [VL, 0];
BD_pt = [VD, 0];

% True wind vector C -> A
quiver(C_pt(1), C_pt(2), -C_pt(1), -C_pt(2), 0, 'Color', [0.15 0.55 0.20], ...
    'LineWidth', 2.0, 'MaxHeadSize', 0.35, 'DisplayName', 'True wind v_{tw} (5.0 m/s)');

% Vehicle speed vectors A -> B
quiver(0, 0, VL, 0, 0, 'Color', col_lin, 'LineWidth', 2.0, 'MaxHeadSize', 0.15, ...
    'DisplayName', sprintf('V Linear (%.2f m/s)', VL));
quiver(0, -0.18, VD, 0, 0, 'Color', col_dug, 'LineStyle', '--', 'LineWidth', 1.7, ...
    'MaxHeadSize', 0.18, 'DisplayName', sprintf('V Dugoff (%.2f m/s)', VD));

% Apparent wind magnitudes C -> B
plot([C_pt(1), BL_pt(1)], [C_pt(2), BL_pt(2)], '-', 'Color', col_lin, 'LineWidth', 1.5, ...
    'DisplayName', sprintf('v_{aw} Linear (%.2f m/s, \\alpha_{aw}=%.1f°)', infoL40.v_aw, infoL40.alpha_aw*180/pi));
plot([C_pt(1), BD_pt(1)], [C_pt(2), BD_pt(2)], '--', 'Color', col_dug, 'LineWidth', 1.4, ...
    'DisplayName', sprintf('v_{aw} Dugoff (%.2f m/s, \\alpha_{aw}=%.1f°)', infoD40.v_aw, infoD40.alpha_aw*180/pi));

% Paper reference speed marker and V_mg projection
plot(15.70, 0, 'ko', 'MarkerFaceColor', [1.0 0.85 0.1], 'MarkerSize', 7, ...
    'DisplayName', 'Paper V = 15.70 m/s');
e_tw  = [cos(phi40), sin(phi40)];
Vmg_L = VL * cos(phi40);
P_vmg = Vmg_L * e_tw;
plot([0, P_vmg(1)], [0, P_vmg(2)], 'k:', 'LineWidth', 1.3, ...
    'DisplayName', sprintf('V_{mg} Linear (%.2f m/s)', Vmg_L));
plot([BL_pt(1), P_vmg(1)], [BL_pt(2), P_vmg(2)], 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');

axis equal;
xlim([-5.2, 17.5]); ylim([-5.5, 9.5]);
xlabel('Course-aligned velocity [m/s]');
ylabel('Cross-course velocity [m/s]');
title('(a) Scaled Velocity Triangle (\phi = 40°, v_{tw} = 5 m/s, \delta_s = 5°)');
legend('Location', 'northwest', 'FontSize', 8.5);

% --- Panel (b): Multi-Equilibrium Longitudinal Force Balance ---
subplot(1, 2, 2); hold on; grid on; box on;

safe40 = Fn_rl40 >= 0;
safe60 = Fn_rl60 >= 0;

% Plot phi = 40° propulsive force (solid = upright, dashed = rolled over)
F40_safe = Fprop40; F40_safe(~safe40) = NaN;
F40_roll = Fprop40; F40_roll(safe40)  = NaN;
plot(u_vec, F40_safe, '-',  'Color', col_dug, 'LineWidth', 2.0, 'DisplayName', 'F_{x,prop} (\phi = 40°, safe)');
plot(u_vec, F40_roll, '--', 'Color', col_dug, 'LineWidth', 1.4, 'DisplayName', 'F_{x,prop} (\phi = 40°, rolled over)');

% Plot phi = 60° propulsive force (solid = upright, dashed = rolled over)
F60_safe = Fprop60; F60_safe(~safe60) = NaN;
F60_roll = Fprop60; F60_roll(safe60)  = NaN;
plot(u_vec, F60_safe, '-',  'Color', col_60, 'LineWidth', 2.0, 'DisplayName', 'F_{x,prop} (\phi = 60°, safe)');
plot(u_vec, F60_roll, '--', 'Color', col_60, 'LineWidth', 1.4, 'DisplayName', 'F_{x,prop} (\phi = 60°, rolled over)');

% Parasitic resistance |R(u)|
plot(u_vec, Fdrag40, 'k-', 'LineWidth', 1.7, 'DisplayName', 'Parasitic drag |R(V)|');

% Mark low-speed (stall threshold) and high-speed equilibria
for i = 1:size(allL40, 1)
    ui = allL40(i, 1);
    Fi = interp1(u_vec, Fdrag40, ui);
    if i == 1
        plot(ui, Fi, 's', 'Color', col_dug, 'MarkerFaceColor', 'w', 'MarkerSize', 7, ...
            'LineWidth', 1.5, 'DisplayName', 'Unstable stall threshold');
    else
        plot(ui, Fi, 'o', 'Color', col_dug, 'MarkerFaceColor', col_dug, 'MarkerSize', 7, ...
            'DisplayName', 'Stable equilibrium (\phi = 40°, safe)');
    end
end
for i = 1:size(allL60, 1)
    ui = allL60(i, 1);
    Fi = interp1(u_vec, Fdrag60, ui);
    if i == 1
        plot(ui, Fi, 's', 'Color', col_60, 'MarkerFaceColor', 'w', 'MarkerSize', 7, ...
            'LineWidth', 1.5, 'HandleVisibility', 'off');
    else
        plot(ui, Fi, 'x', 'Color', col_60, 'MarkerSize', 9, 'LineWidth', 2.0, ...
            'DisplayName', 'Equilibrium (\phi = 60°, rolled over)');
    end
end

xlim([1, 26]); ylim([0, 95]);
xlabel('Forward speed u \approx V [m/s]');
ylabel('Longitudinal force [N]');
title('(b) Longitudinal Equilibrium & Rollover Cutoff (Linear, \delta_s = 5°)');
legend('Location', 'northeast', 'FontSize', 8.2);

save_fig_png(fig1, 'fig_sec3_benchmark_31.png');


%% ================= 2) Section 3.2 Fig. 8(a)-(b) Validation Polar =================
fprintf('Computing Section 3.2 performance polar (Fig. 8 reproduction)...\n');

phi_sweep = 20:2.5:175;
ds_grid   = 0:0.5:45;
N         = numel(phi_sweep);

[V_lin_safe, ds_lin_safe, aaw_lin_safe, gaw_lin_safe, ...
 V_lin_uncon, V_dug_safe, ds_dug_safe] = deal(nan(1, N));

u_seed_safe = 14; u_seed_unc = 18; u_seed_dug = 12;
env_p = struct('v_tw', 8.0, 'phi', 0.0, 'delta_s', 0.0, 'delta_t', 0.0);

for k = 1:N
    env_p.phi = phi_sweep(k) * pi/180;

    % Unconstrained linear envelope
    [V_lin_uncon(k), ~, ~, u_seed_unc] = ...
        best_sail_trim(p_lin, env_p, ds_grid, u_seed_unc, opts, 'fixed_steer', false);

    % Rollover-safe linear envelope
    [V_lin_safe(k), zL_s, infoL_s, ds_lin_safe(k), u_seed_safe] = ...
        best_sail_trim_full(p_lin, env_p, ds_grid, u_seed_safe, opts, 'fixed_steer', true);
    if ~isempty(zL_s)
        beta_k          = atan2(zL_s(2), zL_s(1));
        aaw_lin_safe(k) = infoL_s.alpha_aw * 180/pi;
        gaw_lin_safe(k) = (infoL_s.alpha_aw + beta_k) * 180/pi;
    end

    % Rollover-safe Dugoff envelope
    [V_dug_safe(k), ~, ~, ds_dug_safe(k), u_seed_dug] = ...
        best_sail_trim_full(p_dug, env_p, ds_grid, u_seed_dug, opts, 'fixed_steer', true);
end

% Reference markers reported directly on Reina & Foglia Fig. 8(a)
phi_ref_deg = [30,   45,   60,   90,  120,  150, 165];
gaw_ref_deg = [9.5, 13.3, 15.7, 15.7, 14.8, 11.6, 7.0];

fig2 = figure('Color', 'w', 'Position', [90, 110, 1020, 500]);

ax1 = subplot(1, 2, 1); pos1 = ax1.Position; delete(ax1);
pax1 = polaraxes('Position', pos1); hold(pax1, 'on');
pax1.ThetaZeroLocation = 'top';
pax1.ThetaDir          = 'clockwise';
pax1.ThetaLim          = [0 180];
rlim(pax1, [0 60]);
polarplot(pax1, phi_sweep*pi/180, V_lin_uncon, 'k--', 'LineWidth', 1.4, ...
    'DisplayName', 'Linear (unconstrained)');
polarplot(pax1, phi_sweep*pi/180, V_lin_safe,  '-',  'Color', col_lin, 'LineWidth', 1.9, ...
    'DisplayName', 'Linear (rollover-safe)');
polarplot(pax1, phi_sweep*pi/180, V_dug_safe,  '-.', 'Color', col_60,  'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (safe, \delta_t = 0°)');
polarplot(pax1, 132*pi/180, 31.6, 'ko', 'MarkerFaceColor', [1.0 0.85 0.1], 'MarkerSize', 7.5, ...
    'DisplayName', 'Paper peak (132°, 31.6 m/s)');
legend(pax1, 'Location', 'southoutside', 'FontSize', 8.8);
title(pax1, '(a) Maximum Speed V_{max}(\phi) at v_{tw} = 8 m/s (\delta_t = 0°)');

ax2 = subplot(1, 2, 2); pos2 = ax2.Position; delete(ax2);
pax2 = polaraxes('Position', pos2); hold(pax2, 'on');
pax2.ThetaZeroLocation = 'top';
pax2.ThetaDir          = 'clockwise';
pax2.ThetaLim          = [0 180];
rlim(pax2, [0 18]);
polarplot(pax2, phi_sweep*pi/180, ds_lin_safe,  '-',  'Color', col_lin, 'LineWidth', 1.8, ...
    'DisplayName', '\delta_s^{opt} Linear [°]');
polarplot(pax2, phi_sweep*pi/180, aaw_lin_safe, '--', 'Color', col_lin, 'LineWidth', 1.4, ...
    'DisplayName', '\alpha_{aw} Linear [°]');
polarplot(pax2, phi_sweep*pi/180, ds_dug_safe,  '-.', 'Color', col_60,  'LineWidth', 1.6, ...
    'DisplayName', '\delta_s^{opt} Dugoff [°]');
polarplot(pax2, phi_ref_deg*pi/180, gaw_ref_deg, 'ko', 'MarkerFaceColor', [1.0 0.85 0.1], ...
    'MarkerSize', 6.5, 'DisplayName', 'Paper Fig. 8(a) (\alpha_{aw}+\beta) markers');
legend(pax2, 'Location', 'southoutside', 'FontSize', 8.8);
title(pax2, '(b) Optimal Sail Trim \delta_s^{opt} & Apparent Wind Angle [°]');

save_fig_png(fig2, 'fig_sec3_polar_fig8.png');


%% ================= Local Helper Functions =================

function [Fprop, Fdrag, Fn_rl] = trace_longitudinal_balance(u_vec, p_lin, env, opts)
    M = numel(u_vec);
    [Fprop, Fdrag, Fn_rl] = deal(nan(1, M));
    vr_seed = [0; 0];
    for i = 1:M
        u = u_vec(i);
        [vr, ~, ex] = fsolve(@(vr) lat_yaw_res(u, vr, p_lin, env), vr_seed, opts);
        if ex > 0
            vr_seed = vr;
            [~, info] = windcart_steady_residual([u; vr(1); vr(2)], p_lin, env, 'fixed_steer');
            Fprop(i) = info.F_sail(1) + info.F_tyre_body(1) + p_lin.M * vr(2) * vr(1);
            Fdrag(i) = -info.R_parts(3);
            Fn_rl(i) = info.Fn_raw(3);
        end
    end
end

function res2 = lat_yaw_res(u, vr, p, env)
    r3   = windcart_steady_residual([u; vr(1); vr(2)], p, env, 'fixed_steer');
    res2 = r3(2:3);
end

function [z_fast, z_all, info_fast] = solve_multistart_fixed(p, env, u_list, opts, enforce_rollover)
    z_all = []; info_list = {};
    for k = 1:numel(u_list)
        [z, info, ok] = solve_seed(p, env, [u_list(k); 0; 0], opts, 'fixed_steer', enforce_rollover);
        if ok
            if isempty(z_all) || all(vecnorm(z_all - z(:)', 2, 2) >= 1e-3)
                z_all = [z_all; z(:)']; %#ok<AGROW>
                info_list{end+1} = info; %#ok<AGROW>
            end
        end
    end
    if ~isempty(z_all)
        [~, idx]  = sort(z_all(:,1), 'ascend');
        z_all     = z_all(idx, :);
        info_list = info_list(idx);
        z_fast    = z_all(end, :)';
        info_fast = info_list{end};
    else
        z_fast = []; info_fast = struct();
    end
end

function [V_best, ds_best, info_best, u_seed_out] = ...
        best_sail_trim(p, env, ds_grid, u_seed_in, opts, mode, enforce_rollover)
    [V_best, ~, info_best, ds_best, u_seed_out] = ...
        best_sail_trim_full(p, env, ds_grid, u_seed_in, opts, mode, enforce_rollover);
end

function [V_best, z_best, info_best, ds_best, u_seed_out] = ...
        best_sail_trim_full(p, env, ds_grid, u_seed_in, opts, mode, enforce_rollover)

    Ng = numel(ds_grid);
    V_arr = nan(1, Ng); valid = false(1, Ng);
    z_cell = cell(1, Ng); info_cell = cell(1, Ng);

    u_warm = u_seed_in;
    base_u = [1.2*env.v_tw, 2.4*env.v_tw, 3.8*env.v_tw];

    % Pass 1: coarse sweep (high ds -> low ds to track attached-flow branch smoothly)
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

    % Pass 2: fine 0.02° local sweep warm-started from full 3D state z_best
    ds_fine = max(0, ds_best - 0.6) : 0.02 : min(max(ds_grid), ds_best + 0.6);
    Nf = numel(ds_fine);
    Vf = nan(1, Nf); val_f = false(1, Nf); zf_c = cell(1, Nf); inf_c = cell(1, Nf);

    for j = 1:Nf
        env.delta_s = ds_fine(j) * pi/180;
        [zj, infj, ok] = solve_seed(p, env, z_best, opts, mode, enforce_rollover);
        if ~ok
            [zj, infj] = solve_multi_u(p, env, [z_best(1), 2.5*env.v_tw], opts, mode, enforce_rollover);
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

        % Pass 3: sub-grid rollover/bifurcation bisection or parabolic vertex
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