% plot_sec4_straight_polar.m — Constant-Course (r = 0) Speed Polar & Steer Trim
% Computes equilibria once and exports two standalone wide report figures:
%   1) fig_straight_polar.png  (Section 4: V_max polar with right-side legend)
%   2) fig_sec5_steer_trim.png (Section 5: wide front steering trim at V_max)

clear; clc; close all;

%% ================= Speed & Quality Toggles =================
DRAFT_MODE   = false;  % true: fast preview (<0.5 s, 150 DPI) | false: report quality (~2.5 s, 300 DPI)
USE_PARALLEL = true;   % true: multithreaded parfor ('Threads' pool) | false: serial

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
    phi_sweep = 20:10:175;
    dpi_out   = 150;
else
    phi_sweep = 20:2.5:175;
    dpi_out   = 300;
end

opts_lin = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'trust-region-dogleg', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 40);

opts_dug = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 80);

nw = get_worker_count(USE_PARALLEL);
N  = numel(phi_sweep);
[V_lin, dt_lin, V_asph, dt_asph, V_sand, dt_sand] = deal(nan(1, N));

tic;
parfor (k = 1:N, nw)
    [V_lin(k), dt_lin(k), V_asph(k), dt_asph(k), V_sand(k), dt_sand(k)] = ...
        solve_sec4_point(phi_sweep(k), 8.0, p_lin, p_asph, p_sand, ~DRAFT_MODE, opts_lin, opts_dug);
end
fprintf('Constant-course sweep computed in %.2f s (DRAFT_MODE=%d, workers=%d)\n', toc, DRAFT_MODE, nw);

%% ================= Figure 1 (Section 4): Wide Polar + Right-Side Legend =================
fig1 = figure('Color', 'w', 'Position', [80, 100, 780, 420]);

pax = polaraxes(fig1, 'Units', 'normalized', 'Position', [0.12, 0.07, 0.42, 0.77]);
hold(pax, 'on');
pax.ThetaZeroLocation = 'top';
pax.ThetaDir          = 'clockwise';
pax.ThetaLim          = [0 180];
pax.ThetaTick         = 0:15:180;
rlim(pax, [0 34]);

polarplot(pax, phi_sweep*pi/180, V_lin,  'k-',  'LineWidth', 1.8, ...
    'DisplayName', 'Linear (rollover-limited)');
polarplot(pax, phi_sweep*pi/180, V_asph, 'b--', 'LineWidth', 1.7, ...
    'DisplayName', 'Dugoff \mu = 0.75 (dry asphalt)');
polarplot(pax, phi_sweep*pi/180, V_sand, 'r-.', 'LineWidth', 1.8, ...
    'DisplayName', 'Dugoff \mu = 0.30 (wet sand)');

% title(pax, 'Constant-Course V_{max}(\phi) at v_{tw} = 8 m/s (r = 0)');

% Place legend vertically centered to the right of the semicircle
lg_p = legend(pax);
lg_p.Units    = 'normalized';
lg_p.Position = [0.56, 0.40, 0.36, 0.20];

export_png(fig1, 'fig_straight_polar.png', dpi_out);

%% ================= Figure 2 (Section 5): Wide Front Steering Trim =================
fig2 = figure('Color', 'w', 'Position', [120, 140, 780, 350]);

ax2 = axes(fig2, 'Units', 'normalized', 'Position', [0.10, 0.16, 0.86, 0.73]);
hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
plot(ax2, phi_sweep, dt_lin,  'k-',  'LineWidth', 1.8, 'DisplayName', '\delta_t Linear');
plot(ax2, phi_sweep, dt_asph, 'b--', 'LineWidth', 1.7, 'DisplayName', '\delta_t Dugoff (\mu = 0.75, asphalt)');
plot(ax2, phi_sweep, dt_sand, 'r-.', 'LineWidth', 1.8, 'DisplayName', '\delta_t Dugoff (\mu = 0.30, wet sand)');
yline(ax2, 0, 'k:', 'HandleVisibility', 'off');
xlim(ax2, [20 175]);
ylim(ax2, [-2.0 0.5]);
xlabel(ax2, 'Course true wind angle \phi [°]');
ylabel(ax2, 'Required front steer angle \delta_t [°]');
% title(ax2, 'Front Steering Trim Required to Hold Straight Course at V_{max} (v_{tw} = 8 m/s)');

% Place legend in the open band (-0.15° to -0.65°) so full horizontal width is preserved
legend(ax2, 'Position', [0.18, 0.54, 0.34, 0.20]);

export_png(fig2, 'fig_sec5_steer_trim.png', dpi_out);


%% ================= Local Functions =================

function [V_L, dt_L, V_A, dt_A, V_S, dt_S] = ...
        solve_sec4_point(phi_deg, v_tw, p_lin, p_asph, p_sand, do_refine, opts_lin, opts_dug)

    phi = phi_deg * pi/180;
    env = struct('v_tw', v_tw, 'phi', phi, 'delta_s', 0.0, 'delta_t', 0.0);

    % 1. Linear (r = 0)
    [V_Lu, z_Lu, ds_Lu] = golden_straight(p_lin, env, 0.0, min(18, max(4, phi_deg - 4)), [], opts_lin, 8, false);
    [~, inf_Lu] = windcart_steady_residual(z_Lu, p_lin, set_ds(env, ds_Lu), 'trim_steer_straight');

    if ~inf_Lu.rolled_over
        V_L = V_Lu; dt_L = z_Lu(3) * 180/pi; ds_L = ds_Lu; z_L = z_Lu;
    else
        w0 = [0.65 * z_Lu(1); z_Lu(2); z_Lu(3); (ds_Lu + 5.5) * pi/180];
        [wL, ~, exL] = fsolve(@(w) rollover_straight_res(w, p_lin, env), w0, opts_lin);
        [r4L, ~]     = rollover_straight_res(wL, p_lin, env);
        if exL > 0 && norm(r4L) < 1e-7 && wL(1) > 1.0 && wL(4) >= 0
            z_L  = wL(1:3);
            V_L  = hypot(z_L(1), z_L(2));
            dt_L = z_L(3) * 180/pi;
            ds_L = wL(4) * 180/pi;
        else
            [V_L, dt_L, ds_L, z_L] = sweep_and_refine(p_lin, env, ds_Lu + 8, 0.0, [], do_refine, opts_dug);
        end
    end

    % 2. Dugoff Asphalt (mu = 0.75, r = 0)
    if ~inf_Lu.rolled_over
        [V_A, zA] = golden_straight(p_asph, env, 0.0, max(3.0, ds_L + 3.0), z_L, opts_dug, 12, true);
        dt_A = zA(3) * 180/pi;
    else
        w0A = [z_L(1); z_L(2); -1.1*pi/180; max(0.05, (ds_L - 1.0)) * pi/180];
        [wA, ~, exA] = fsolve(@(w) rollover_straight_res(w, p_asph, env), w0A, opts_dug);
        [r4A, ~]     = rollover_straight_res(wA, p_asph, env);
        if exA > 0 && norm(r4A) < 1e-7 && wA(1) > 1.0 && wA(4) >= 0
            V_A  = hypot(wA(1), wA(2));
            dt_A = wA(3) * 180/pi;
        else
            [V_A, dt_A] = sweep_and_refine(p_asph, env, min(22, ds_L + 4), 0.0, z_L, do_refine, opts_dug);
        end
    end

    % 3. Dugoff Wet Sand (mu = 0.30, r = 0)
    ds_hi_sand = min(22, ds_L + 4.0);
    [V_S, dt_S] = sweep_and_refine(p_sand, env, ds_hi_sand, 0.0, [], do_refine, opts_dug);
end

function [r4, info] = rollover_straight_res(w, p, env)
    env.delta_s = w(4);
    [r3, info]  = windcart_steady_residual(w(1:3), p, env, 'trim_steer_straight');
    r4 = [r3; (info.Fn_raw(3) - 1.5e-3) / 100];
end

function [V_best, dt_best, ds_best, z_best] = ...
        sweep_and_refine(p, env, ds_hi, ds_lo, z_init, do_refine, opts_dug)

    if do_refine, step_d = 0.5; else, step_d = 1.25; end
    ds_vec = ds_hi : -step_d : ds_lo;
    if ds_vec(end) > ds_lo, ds_vec = [ds_vec, ds_lo]; end
    Ng = numel(ds_vec);

    V_arr  = nan(1, Ng);
    ok_arr = false(1, Ng);
    z_cell = cell(1, Ng);
    z_seed = z_init;

    for i = 1:Ng
        env_i = set_ds(env, ds_vec(i));
        if isempty(z_seed)
            u_est = (env.v_tw * sin(env.phi)) / tan(env_i.delta_s + 3.5*pi/180) - env.v_tw * cos(env.phi);
            if u_est < 0.8, continue; end
            z_try = [min(6*env.v_tw, max(2.0, u_est)); 0; 0];
        else
            z_try = z_seed;
        end

        [zi, infi, oki] = solve_dug_str(p, env_i, z_try, opts_dug);
        if oki
            z_seed = zi;
            if ~infi.rolled_over
                ok_arr(i) = true;
                V_arr(i)  = hypot(zi(1), zi(2));
                z_cell{i} = zi;
            else
                break;
            end
        elseif any(ok_arr)
            break;
        end
    end

    if ~any(ok_arr)
        V_best = NaN; dt_best = NaN; ds_best = NaN; z_best = [];
        return;
    end

    [V_best, ib] = max(V_arr);
    ds_best      = ds_vec(ib);
    z_best       = z_cell{ib};
    dt_best      = z_best(3) * 180/pi;

    if ~do_refine, return; end

    if ib < Ng && ~ok_arr(ib + 1)
        ds_ok = ds_vec(ib); ds_fail = ds_vec(ib + 1); z_ok = z_best;
        for b = 1:14
            ds_mid = 0.5 * (ds_ok + ds_fail);
            [zm, infm, okm] = solve_dug_str(p, set_ds(env, ds_mid), z_ok, opts_dug);
            if okm && ~infm.rolled_over && abs(zm(1) - z_ok(1)) < 2.5
                ds_ok = ds_mid; z_ok = zm;
            else
                ds_fail = ds_mid;
            end
        end
        V_edge = hypot(z_ok(1), z_ok(2));
        if V_edge > V_best
            V_best = V_edge; z_best = z_ok; ds_best = ds_ok; dt_best = z_ok(3) * 180/pi;
        end
        a_gs = ds_ok;
        b_gs = ds_vec(max(1, ib - 1));
        [V_gs, z_gs, ds_gs] = golden_straight(p, env, a_gs, b_gs, z_best, opts_dug, 14, true);
        if V_gs > V_best
            V_best = V_gs; z_best = z_gs; ds_best = ds_gs; dt_best = z_gs(3) * 180/pi;
        end
    else
        a_gs = ds_vec(min(Ng, ib + 1));
        b_gs = ds_vec(max(1,  ib - 1));
        [V_gs, z_gs, ds_gs] = golden_straight(p, env, a_gs, b_gs, z_best, opts_dug, 16, true);
        if V_gs > V_best
            V_best = V_gs; z_best = z_gs; ds_best = ds_gs; dt_best = z_gs(3) * 180/pi;
        end
    end
end

function [V_b, z_b, ds_b] = golden_straight(p, env, a, b, z_seed, opts, n_it, enforce_roll)
    gr   = (sqrt(5) - 1) / 2;
    V_b  = -inf; z_b = z_seed; ds_b = 0.5 * (a + b);
    if b - a < 1e-6, return; end

    d1 = b - gr * (b - a);
    d2 = a + gr * (b - a);
    [V1, z1] = eval_point_str(p, env, d1, z_seed, opts, enforce_roll);
    [V2, z2] = eval_point_str(p, env, d2, z_seed, opts, enforce_roll);

    for it = 1:n_it
        if V1 > V2
            if V1 > V_b, V_b = V1; z_b = z1; ds_b = d1; end
            b = d2; d2 = d1; V2 = V1; z2 = z1;
            d1 = b - gr * (b - a);
            [V1, z1] = eval_point_str(p, env, d1, z_b, opts, enforce_roll);
        else
            if V2 > V_b, V_b = V2; z_b = z2; ds_b = d2; end
            a = d1; d1 = d2; V1 = V2; z1 = z2;
            d2 = a + gr * (b - a);
            [V2, z2] = eval_point_str(p, env, d2, z_b, opts, enforce_roll);
        end
    end
end

function [V, z] = eval_point_str(p, env, ds_deg, z_seed, opts, enforce_roll)
    env_i = set_ds(env, ds_deg);
    if isempty(z_seed)
        u_est = (env.v_tw * sin(env.phi)) / tan(env_i.delta_s + 3.0*pi/180) - env.v_tw * cos(env.phi);
        z0    = [min(7*env.v_tw, max(2.5, u_est)); 0; 0];
    else
        z0    = z_seed;
    end
    [z, inf, ok] = solve_dug_str(p, env_i, z0, opts);
    if ok && (~enforce_roll || ~inf.rolled_over)
        V = hypot(z(1), z(2));
    else
        V = -inf;
    end
end

function [z, info, ok] = solve_dug_str(p, env, z0, opts)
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