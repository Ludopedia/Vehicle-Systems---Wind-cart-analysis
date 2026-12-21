% plot_sec4_multiwind_polar.m — Multi-Wind Constant-Course (r = 0) Speed Polar
% Computes Linear, Dry Asphalt (mu = 0.75), and Wet Sand (mu = 0.30) across VTW_LIST,
% prints all three peak speeds per wind speed to the console, and plots selected curves
% via INCLUDE_ASPHALT and INCLUDE_WET_SAND toggles.
% Style-guide compliant: no internal title, readable print fonts, tight padding.
% Exports: Images/fig_multiwind_polar.png

clear; clc; close all;

%% ================= Toggles =================
DRAFT_MODE       = false;         % true: fast preview (150 DPI) | false: report quality (300 DPI)
USE_PARALLEL     = true;          % true: multithreaded parfor   | false: serial
INCLUDE_ASPHALT  = false;         % true: plot Dugoff mu = 0.75  | false: omit from plot
INCLUDE_WET_SAND = true;          % true: plot Dugoff mu = 0.30  | false: omit from plot
VTW_LIST         = [5, 12, 16];   % true wind speeds [m/s] (change 18 -> 16 if preferred)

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
    phi_sweep = 20:10:170;
    dpi_out   = 150;
else
    phi_sweep = 15:2.5:175;
    dpi_out   = 300;
end

opts_lin = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'trust-region-dogleg', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 50);

opts_dug = optimoptions('fsolve', 'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10, 'MaxIterations', 80);

nw   = get_worker_count(USE_PARALLEL);
Nphi = numel(phi_sweep);
Nvtw = numel(VTW_LIST);
Ntot = Nphi * Nvtw;

[V_lin_flat, V_asph_flat, V_sand_flat] = deal(nan(1, Ntot));

tic;
parfor (idx = 1:Ntot, nw)
    [i_phi, j_v] = ind2sub([Nphi, Nvtw], idx);
    % Always solve all three models so console summary always prints all 3 max speeds
    [V_lin_flat(idx), V_asph_flat(idx), V_sand_flat(idx)] = ...
        solve_multiwind_point(phi_sweep(i_phi), VTW_LIST(j_v), ...
            p_lin, p_asph, p_sand, ~DRAFT_MODE, opts_lin, opts_dug);
end

V_lin  = reshape(V_lin_flat,  [Nphi, Nvtw]);
V_asph = reshape(V_asph_flat, [Nphi, Nvtw]);
V_sand = reshape(V_sand_flat, [Nphi, Nvtw]);
fprintf('Multi-wind polar computed in %.2f s (plot asphalt=%d, wet_sand=%d, workers=%d)\n', ...
    toc, INCLUDE_ASPHALT, INCLUDE_WET_SAND, nw);

%% ================= Console Peak Summary (Always All 3 Models) =================
for j = 1:Nvtw
    [vL, iL] = max(V_lin(:, j),  [], 'omitnan');
    [vA, iA] = max(V_asph(:, j), [], 'omitnan');
    [vS, iS] = max(V_sand(:, j), [], 'omitnan');
    fprintf(['v_tw = %4.1f m/s | Linear: V_max = %5.2f m/s (%.2fx, phi = %5.1f°) ', ...
             '| Asphalt (0.75): V_max = %5.2f m/s (%+5.1f%%, phi = %5.1f°) ', ...
             '| Wet sand (0.30): V_max = %5.2f m/s (%+5.1f%%, phi = %5.1f°)\n'], ...
        VTW_LIST(j), ...
        vL, vL / VTW_LIST(j), phi_sweep(iL), ...
        vA, 100 * (vA - vL) / vL, phi_sweep(iA), ...
        vS, 100 * (vS - vL) / vL, phi_sweep(iS));
end

%% ================= Polar Figure (Style-Guide Compliant) =================
cols = [0.00, 0.55, 0.35;   % v_tw #1 (teal/green)
        0.00, 0.38, 0.82;   % v_tw #2 (blue)
        0.82, 0.18, 0.12;   % v_tw #3 (crimson)
        0.45, 0.20, 0.65];  % v_tw #4 (purple, if needed)

fig = figure('Color', 'w', 'Position', [80, 100, 820, 450]);
pax = polaraxes(fig, 'Units', 'normalized', 'Position', [0.05, 0.08, 0.45, 0.84], 'FontSize', 11);
hold(pax, 'on');
pax.ThetaZeroLocation = 'top';
pax.ThetaDir          = 'clockwise';
pax.ThetaLim          = [0 180];
pax.ThetaTick         = 0:15:180;

% Scale radial limit to plotted curves only
V_plotted = V_lin(:);
if INCLUDE_ASPHALT,  V_plotted = [V_plotted; V_asph(:)]; end
if INCLUDE_WET_SAND, V_plotted = [V_plotted; V_sand(:)]; end
v_all_max = max(V_plotted, [], 'omitnan');
r_top     = max(40, ceil((v_all_max + 1.5) / 10) * 10);
rlim(pax, [0, r_top]);
pax.RTick = 0:10:r_top;

phi_rad = phi_sweep(:) * pi/180;
for j = 1:Nvtw
    cj = cols(mod(j - 1, size(cols, 1)) + 1, :);
    polarplot(pax, phi_rad, V_lin(:, j), '-', 'Color', cj, 'LineWidth', 1.8, ...
        'DisplayName', sprintf('v_{tw} = %g m/s, Linear', VTW_LIST(j)));
    if INCLUDE_ASPHALT
        polarplot(pax, phi_rad, V_asph(:, j), '--', 'Color', cj, 'LineWidth', 1.8, ...
            'DisplayName', sprintf('v_{tw} = %g m/s, Dugoff (\\mu = 0.75)', VTW_LIST(j)));
    end
    if INCLUDE_WET_SAND
        % Use clean dashed line when asphalt is hidden, dash-dot when both are shown
        if INCLUDE_ASPHALT, ls_sand = '-.'; else, ls_sand = '--'; end
        polarplot(pax, phi_rad, V_sand(:, j), ls_sand, 'Color', cj, 'LineWidth', 1.8, ...
            'DisplayName', sprintf('v_{tw} = %g m/s, Dugoff (\\mu = 0.30)', VTW_LIST(j)));
    end
end

lg = legend(pax, 'FontSize', 10);
lg.Units = 'normalized';
drawnow;
lg_sz = lg.Position(3:4);
lg.Position = [0.53, max(0.06, 0.50 - 0.5 * lg_sz(2)), lg_sz(1), lg_sz(2)];

export_png(fig, 'fig_multiwind_polar.png', dpi_out);


%% ================= Local Solver Functions =================

function [V_L, V_A, V_S] = solve_multiwind_point(phi_deg, v_tw, ...
        p_lin, p_asph, p_sand, do_refine, opts_lin, opts_dug)

    V_L = NaN; V_A = NaN; V_S = NaN;
    phi = phi_deg * pi/180;
    env = struct('v_tw', v_tw, 'phi', phi, 'delta_s', 0.0, 'delta_t', 0.0);

    % Dynamic upper sail-trim bound (high winds require large delta_s to prevent rollover)
    ds_upper = min(78.0, max(4.0, phi_deg - 1.5));

    % 1. Linear rollover-safe envelope (r = 0)
    [V_L, ~, ds_L, z_L, hit_roll_L] = sweep_and_refine(p_lin, env, ds_upper, 0.0, do_refine, opts_lin);
    if ~isfinite(V_L), return; end

    if hit_roll_L && do_refine
        w0L = [z_L; max(0.02, ds_L) * pi/180];
        [wL, ~, exL] = fsolve(@(w) rollover_straight_res(w, p_lin, env), w0L, opts_lin);
        [r4L, infL]  = rollover_straight_res(wL, p_lin, env);
        if exL > 0 && norm(r4L) < 1e-7 && wL(1) > 0.5 && wL(4) >= 0 && abs(infL.alpha_s) <= 15*pi/180
            V_cand = hypot(wL(1), wL(2));
            if V_cand >= 0.95 * V_L
                V_L  = V_cand;
                z_L  = wL(1:3);
                ds_L = wL(4) * 180/pi;
            end
        end
    end

    % 2. Dugoff Dry Asphalt (mu = 0.75, r = 0)
    ds_hi_asph = min(ds_upper, ds_L + 12.0);
    if hit_roll_L && do_refine
        w0A = [z_L(1); z_L(2); -1.1*pi/180; max(0.02, ds_L) * pi/180];
        [wA, ~, exA] = fsolve(@(w) rollover_straight_res(w, p_asph, env), w0A, opts_dug);
        [r4A, infA]  = rollover_straight_res(wA, p_asph, env);
        if exA > 0 && norm(r4A) < 1e-7 && wA(1) > 0.5 && wA(4) >= 0 && abs(infA.alpha_s) <= 15*pi/180 ...
                && abs(atan2(wA(2), wA(1))) <= 25*pi/180
            V_A = hypot(wA(1), wA(2));
        end
    end
    if ~isfinite(V_A)
        [V_A] = sweep_and_refine(p_asph, env, ds_hi_asph, 0.0, do_refine, opts_dug);
    end

    % 3. Dugoff Wet Sand (mu = 0.30, r = 0)
    ds_hi_sand = min(ds_upper, max(ds_L + 18.0, 35.0));
    [V_S] = sweep_and_refine(p_sand, env, ds_hi_sand, 0.0, do_refine, opts_dug);
end

function [r4, info] = rollover_straight_res(w, p, env)
    env.delta_s = w(4);
    [r3, info]  = windcart_steady_residual(w(1:3), p, env, 'trim_steer_straight');
    r4 = [r3; (info.Fn_raw(3) - 1.5e-3) / 100];
end

function [V_best, dt_best, ds_best, z_best, hit_limit] = ...
        sweep_and_refine(p, env, ds_hi, ds_lo, do_refine, opts)

    if do_refine, step_d = 1.0; else, step_d = 2.0; end
    ds_vec = ds_hi : -step_d : ds_lo;
    if isempty(ds_vec) || ds_vec(end) > ds_lo, ds_vec = [ds_vec, ds_lo]; end
    Ng = numel(ds_vec);

    V_arr     = nan(1, Ng);
    ok_arr    = false(1, Ng);
    z_cell    = cell(1, Ng);
    z_seed    = [];
    hit_limit = false;

    for i = 1:Ng
        env_i = set_ds(env, ds_vec(i));
        [zi, infi, oki] = solve_with_seeds(p, env_i, z_seed, opts);
        if oki
            z_seed = zi;
            if ~infi.rolled_over
                ok_arr(i) = true;
                V_arr(i)  = hypot(zi(1), zi(2));
                z_cell{i} = zi;
            else
                hit_limit = true;
                break;
            end
        elseif any(ok_arr)
            hit_limit = true;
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

    jump_max = max(3.0, 0.5 * env.v_tw);

    if ib < Ng && ~ok_arr(ib + 1)
        ds_ok = ds_vec(ib); ds_fail = ds_vec(ib + 1); z_ok = z_best;
        for b = 1:14
            ds_mid = 0.5 * (ds_ok + ds_fail);
            [zm, infm, okm] = solve_dug_str(p, set_ds(env, ds_mid), z_ok, opts);
            if okm && ~infm.rolled_over && abs(zm(1) - z_ok(1)) < jump_max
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
        [V_gs, z_gs, ds_gs] = golden_straight(p, env, a_gs, b_gs, z_best, opts, 14, true);
        if V_gs > V_best
            V_best = V_gs; z_best = z_gs; ds_best = ds_gs; dt_best = z_gs(3) * 180/pi;
        end
    else
        a_gs = ds_vec(min(Ng, ib + 1));
        b_gs = ds_vec(max(1,  ib - 1));
        [V_gs, z_gs, ds_gs] = golden_straight(p, env, a_gs, b_gs, z_best, opts, 16, true);
        if V_gs > V_best
            V_best = V_gs; z_best = z_gs; ds_best = ds_gs; dt_best = z_gs(3) * 180/pi;
        end
    end
end

function [zi, infi, oki] = solve_with_seeds(p, env_i, z_seed, opts)
    if ~isempty(z_seed)
        [zi, infi, oki] = solve_dug_str(p, env_i, z_seed, opts);
        if oki, return; end
    end
    for aoa_deg = [2.2, 8.5]
        gam_est = env_i.delta_s + aoa_deg * pi/180;
        if gam_est <= 0.02 || gam_est >= pi - 0.02, continue; end
        u_est = (env_i.v_tw * sin(env_i.phi)) / tan(gam_est) - env_i.v_tw * cos(env_i.phi);
        if u_est < 0.8, continue; end
        z_try = [min(8 * env_i.v_tw, max(1.5, u_est)); 0; 0];
        [zi, infi, oki] = solve_dug_str(p, env_i, z_try, opts);
        if oki, return; end
    end
    zi = []; infi = struct(); oki = false;
end

function [V_b, z_b, ds_b] = golden_straight(p, env, a, b, z_seed, opts, n_it, enforce_roll)
    gr  = (sqrt(5) - 1) / 2;
    V_b = -inf; z_b = z_seed; ds_b = 0.5 * (a + b);
    if b - a < 1e-6, return; end

    d1 = b - gr * (b - a);
    d2 = a + gr * (b - a);
    [V1, z1] = eval_point_str(p, env, d1, z_seed, opts, enforce_roll);
    [V2, z2] = eval_point_str(p, env, d2, z_seed, opts, enforce_roll);

    for it = 1:n_it
        if V1 >= V2
            if isfinite(V1) && V1 > V_b, V_b = V1; z_b = z1; ds_b = d1; end
            b = d2; d2 = d1; V2 = V1; z2 = z1;
            d1 = b - gr * (b - a);
            [V1, z1] = eval_point_str(p, env, d1, z_b, opts, enforce_roll);
        else
            if isfinite(V2) && V2 > V_b, V_b = V2; z_b = z2; ds_b = d2; end
            a = d1; d1 = d2; V1 = V2; z1 = z2;
            d2 = a + gr * (b - a);
            [V2, z2] = eval_point_str(p, env, d2, z_b, opts, enforce_roll);
        end
    end
end

function [V, z] = eval_point_str(p, env, ds_deg, z_seed, opts, enforce_roll)
    [z, inf, ok] = solve_with_seeds(p, set_ds(env, ds_deg), z_seed, opts);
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