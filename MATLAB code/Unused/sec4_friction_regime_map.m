% sec4_friction_regime_map.m — Section 4.2 Grip-Limited vs. Rollover-Limited Regimes
%
% Sweeps lateral friction mu in [0.15, 0.85] at constant course (r = 0, v_tw = 8 m/s)
% for phi = 132° (broad-reach peak) and phi = 90° (beam reach), comparing mu_r = 0
% against realistic rolling resistance mu_r = 0.015.
%
% Exports: fig_sec4_friction_regime.png

clear; clc; close all;

%% ================= Parameters =================
p = set_vehicle_param();
p.rho_air          = 1.225;
p.Ca_f             = 3400;
p.Ca_r             = 3400;
p.CoE_height       = 1.70;
p.wheel_speed_unit = 'rev_s';

opts = optimoptions('fsolve', 'Display', 'off', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, ...
    'MaxIterations', 250, 'Algorithm', 'levenberg-marquardt');

% Analytical critical friction where rear lateral grip equals rollover demand:
%   F_{y,r,roll} = (a / L) * (tr / (2 * z_CoE)) * F_{z,r} = mu_crit * F_{z,r}
mu_crit = (p.a / p.L) * (p.tr / (2 * p.CoE_height));

mu_grid = linspace(0.15, 0.85, 36);
ds_grid = 0:0.5:45;

fprintf('Sweeping friction mu in [0.15, 0.85] (analytical mu_crit = %.3f)...\n', mu_crit);

% Dugoff sweeps
s132_mr0  = sweep_mu(p, 8.0, 132, 0.000, mu_grid, ds_grid, opts);
s132_mr15 = sweep_mu(p, 8.0, 132, 0.015, mu_grid, ds_grid, opts);
s90_mr0   = sweep_mu(p, 8.0,  90, 0.000, mu_grid, ds_grid, opts);
s90_mr15  = sweep_mu(p, 8.0,  90, 0.015, mu_grid, ds_grid, opts);

% Linear references (independent of mu)
p_lin = p; p_lin.tyre_model = 'linear';
p_lin.mu_r = 0.000; V_lin132_0  = single_point_vmax(p_lin, 8.0, 132, ds_grid, opts);
p_lin.mu_r = 0.015; V_lin132_15 = single_point_vmax(p_lin, 8.0, 132, ds_grid, opts);

col_132 = [0.00, 0.38, 0.80];
col_90  = [0.85, 0.20, 0.10];

%% ================= Plot Regime Transition Figure =================
fig = figure('Color', 'w', 'Position', [80, 100, 1080, 450]);

% --- Panel (a): V_max vs. friction coefficient mu ---
subplot(1, 2, 1); hold on; grid on; box on;
plot(mu_grid, s132_mr0.V,  '-',  'Color', col_132, 'LineWidth', 2.0, ...
    'DisplayName', 'Dugoff \phi = 132° (\mu_r = 0)');
plot(mu_grid, s132_mr15.V, '--', 'Color', col_132, 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \phi = 132° (\mu_r = 0.015)');
plot(mu_grid, s90_mr0.V,   '-',  'Color', col_90,  'LineWidth', 2.0, ...
    'DisplayName', 'Dugoff \phi = 90° (\mu_r = 0)');
plot(mu_grid, s90_mr15.V,  '--', 'Color', col_90,  'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \phi = 90° (\mu_r = 0.015)');

yline(V_lin132_0,  'k:',  'LineWidth', 1.3, 'DisplayName', 'Linear \phi = 132° (\mu_r = 0 / 0.015)');
yline(V_lin132_15, 'k:',  'LineWidth', 1.3, 'HandleVisibility', 'off');
xline(mu_crit, 'k-.', sprintf('\\mu_{crit} = %.2f', mu_crit), ...
    'LineWidth', 1.3, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');

xlim([0.15, 0.85]); ylim([14, 33]);
xlabel('Tyre-ground friction coefficient \mu [-]');
ylabel('Maximum straight-course speed V_{max} [m/s]');
title('(a) Grip-Limited to Rollover-Limited Speed Transition (v_{tw} = 8 m/s)');
legend('Location', 'southeast', 'FontSize', 8.5);

% --- Panel (b): Inner-rear wheel load F_{z,rl} & leeway |beta| at V_max ---
subplot(1, 2, 2); hold on; grid on; box on;

yyaxis left;
ax = gca; ax.YColor = [0.10, 0.10, 0.10];
plot(mu_grid, s132_mr0.Fn_rl, '-',  'Color', [0.10 0.10 0.10], 'LineWidth', 1.9, ...
    'DisplayName', 'F_{z,rl} (\phi = 132°)');
plot(mu_grid, s90_mr0.Fn_rl,  '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.6, ...
    'DisplayName', 'F_{z,rl} (\phi = 90°)');
ylabel('Inner rear wheel load F_{z,rl} at V_{max} [N]');
ylim([-5, 160]);

yyaxis right;
ax.YColor = col_90;
plot(mu_grid, abs(s132_mr0.beta), '-.', 'Color', col_90, 'LineWidth', 1.9, ...
    'DisplayName', '|\beta| (\phi = 132°)');
plot(mu_grid, abs(s90_mr0.beta),  ':',  'Color', col_90, 'LineWidth', 1.9, ...
    'DisplayName', '|\beta| (\phi = 90°)');
ylabel('Leeway angle magnitude |\beta| at V_{max} [°]');
ylim([0, 7.5]);

xline(mu_crit, 'k-.', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlim([0.15, 0.85]);
xlabel('Tyre-ground friction coefficient \mu [-]');
title('(b) Wheel Unloading vs. Sideslip Scrub Growth (\mu_r = 0)');
legend('Location', 'northeast', 'FontSize', 8.6);

save_fig_png(fig, 'fig_sec4_friction_regime.png');


%% ================= Local Helper Functions =================

function Vb = single_point_vmax(p, v_tw, phi_deg, ds_grid, opts)
    env = struct('v_tw', v_tw, 'phi', phi_deg*pi/180, 'delta_s', 0.0, 'delta_t', 0.0);
    [Vb, ~, ~, ~, ~] = best_sail_trim_full(p, env, ds_grid, 22, opts);
end

function out = sweep_mu(p, v_tw, phi_deg, mu_r_val, mu_grid, ds_grid, opts)
    p.tyre_model = 'dugoff';
    p.mu_r       = mu_r_val;
    M = numel(mu_grid);
    [out.V, out.Fn_rl, out.beta, out.delta_t] = deal(nan(1, M));
    env = struct('v_tw', v_tw, 'phi', phi_deg*pi/180, 'delta_s', 0.0, 'delta_t', 0.0);

    u_seed = 26;
    for k = M:-1:1 % sweep high mu -> low mu for smooth continuation
        p.mu = mu_grid(k);
        [Vb, zb, infb, ~, u_seed] = best_sail_trim_full(p, env, ds_grid, u_seed, opts);
        if ~isempty(zb)
            out.V(k)       = Vb;
            out.Fn_rl(k)   = infb.Fn_raw(3);
            out.beta(k)    = atan2(zb(2), zb(1)) * 180/pi;
            out.delta_t(k) = zb(3) * 180/pi;
        end
    end
end

function [V_best, z_best, info_best, ds_best, u_seed_out] = ...
        best_sail_trim_full(p, env, ds_grid, u_seed_in, opts)

    Ng = numel(ds_grid);
    V_arr = nan(1, Ng); valid = false(1, Ng);
    z_cell = cell(1, Ng); info_cell = cell(1, Ng);
    u_warm = u_seed_in;
    base_u = [1.2*env.v_tw, 2.3*env.v_tw, 3.6*env.v_tw];

    for i = Ng:-1:1
        env.delta_s = ds_grid(i) * pi/180;
        u_try = unique([round(u_warm, 2), base_u], 'stable');
        [zf, inf_f] = solve_multi_u(p, env, u_try, opts);
        if ~isempty(zf)
            valid(i) = true; V_arr(i) = hypot(zf(1), zf(2));
            z_cell{i} = zf; info_cell{i} = inf_f; u_warm = zf(1);
        end
    end

    if ~any(valid)
        V_best = NaN; z_best = []; info_best = struct(); ds_best = NaN; u_seed_out = u_seed_in;
        return;
    end

    [V_best, ib] = max(V_arr);
    ds_best = ds_grid(ib); z_best = z_cell{ib}; info_best = info_cell{ib};

    ds_fine = max(0, ds_best - 0.6) : 0.02 : min(max(ds_grid), ds_best + 0.6);
    Nf = numel(ds_fine);
    Vf = nan(1, Nf); val_f = false(1, Nf); zf_c = cell(1, Nf); inf_c = cell(1, Nf);

    for j = 1:Nf
        env.delta_s = ds_fine(j) * pi/180;
        [zj, infj, ok] = solve_seed(p, env, z_best, opts);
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
                [zm, infm, okm] = solve_seed(p, env, z_ok, opts);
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
                [zv, infv, okv] = solve_seed(p, env, z_best, opts);
                if okv && hypot(zv(1), zv(2)) > V_best
                    ds_best = ds_v; z_best = zv; info_best = infv; V_best = hypot(zv(1), zv(2));
                end
            end
        end
    end
    u_seed_out = z_best(1);
end

function [z_fast, info_fast] = solve_multi_u(p, env, u_list, opts)
    z_fast = []; info_fast = struct(); u_max = -inf;
    for k = 1:numel(u_list)
        [z, info, ok] = solve_seed(p, env, [u_list(k); 0; 0], opts);
        if ok && z(1) > u_max
            u_max = z(1); z_fast = z; info_fast = info;
        end
    end
end

function [z, info, ok] = solve_seed(p, env, z0, opts)
    ok = false; z = []; info = struct();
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