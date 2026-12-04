# Three-Wheel Wind Cart Dynamics Paper — Team Overview

This document is a shared guide for both of us. It explains the **goal** of our paper, how the **paper is structured**, and **what each of us needs to do** so we can work efficiently without getting blocked on code dependencies.

## 1. Goal of the Paper

Our baseline reference is **Reina & Foglia (2019)**, *"Modelling and handling dynamics of a wind-driven vehicle"* (*Vehicle System Dynamics*), which models a three-wheel wind-propelled land-yacht using planar rigid-body dynamics, NACA0012 sail aerodynamics, lateral weight transfer, and a **rollover stability check** ($F_{z,\text{windward}} > 0$).

However, the paper pairs dynamic wheel load transfer with a **load-independent linear tyre model** ($F_{y,i} = -C_{\alpha,i}\alpha_i$) and evaluates stability primarily through rollover limits.

**Our core goal** is to adapt an existing vehicle dynamics simulation framework (`equations_of_motion_2.m`, which uses dynamic normal loads and a non-linear **Dugoff tyre model**) to a **three-wheel wind cart**, and test whether **checking only the rollover limit is enough**, or whether **tyre saturation** on **asphalt** and **compact sand** noticeably changes steady-state speed, leeway drift ($\beta$), counter-steer ($\delta_t$), and transient gust handling. 

## 2. Paper Structure

1. **Section 1: Introduction & Literature Context**

   * Context of wind-propelled ground vehicles / land-sailing and Reina & Foglia's (2019) model.

   * The modeling gap: severe lateral load transfer unloads the windward rear tyre, yet linear tyres ignore load/saturation limits.

   * Research objective, asphalt vs. compact sand comparison, and overview of our work split.

2. **Section 2: Surface Parameters & Baseline Rollover vs. Saturation Check**

   * Parameter sets for **dry asphalt** and **compact sand** (friction $\mu$, rolling resistance $\mu_r$, tyre stiffnesses, geometry, and sail parameters).

   * Quick closed-form steady-state check comparing rollover vs. axle/wheel saturation thresholds.

3. **Section 3: Steady-State Performance, Leeway & Handling**

   * Speed polar curves ($V_{\max}$ and windward speed made good $V_{mg}$) across wind angles $\phi$.

   * How windward rear-wheel unloading and Dugoff saturation increase leeway angle $\beta$, affect sail angle of attack $\alpha_s$, and reduce forward thrust.

   * Effective rear-axle stiffness loss, Neutral Steer Point (NSP) shift toward oversteer, and steady-state counter-steer $\delta_t$ / steering drag when the sail Center of Effort (CoE) is offset.

4. **Section 4: Transient Gust Handling & Conclusions**

   * Time-domain crosswind gust simulations (building on Section 4 of Reina & Foglia) comparing yaw rate $r(t)$ and trajectory $(X, Y)$ on asphalt and compact sand.

   * Practical conclusions on when rollover-only checks suffice vs. when Dugoff saturation matters, plus model limitations and future work.

## 3. Shared Conventions & Data Interface (Agree Before Coding)

Because you have read the paper, we will align our variables with Reina & Foglia's notation while keeping SI base units in code:

* **Units:** SI units inside all functions and `.mat` structs (`m`, `s`, `kg`, `N`, `rad`, `m/s`, `rad/s`). Convert angles to `deg` only for plotting labels/axes if helpful.

* **Angles & signs:**

  * `alpha_s`: Sail angle of attack in `rad` (Eq. 7: $\alpha_s = (\alpha_{aw} + \beta) - \delta_s$).

  * `delta_s`: Sail trim angle in `rad`.

  * `delta_t`: Front tyre steer angle in `rad`.

  * `beta`: Vehicle slip / leeway angle in `rad` ($\beta = \arctan(v/u)$).

  * `phi`: True wind angle in `rad` ($\phi = \alpha_{tw} - (\psi + \beta)$).

### Explicit I/O Specification for Teammate's Functions

#### A. NACA0012 Aerodynamic Coefficient Function

Suggested signature:

```
function [CL, CD] = naca0012_coeffs(alpha_s)

```

* **Inputs:**

  * `alpha_s` `[rad]` (scalar or array): Sail angle of attack as defined in Eq. (7) of Reina & Foglia.

* **Outputs:**

  * `CL` `[-]` (same size as `alpha_s`): Lift coefficient interpolated from Figure 3 of Reina & Foglia for NACA0012.

  * `CD` `[-]` (same size as `alpha_s`): Drag coefficient interpolated from Figure 3 of Reina & Foglia for NACA0012.

* **Expected behavior:** Handle negative angles symmetrically if needed ($C_L(-\alpha_s) = -C_L(\alpha_s)$, $C_D(-\alpha_s) = C_D(\alpha_s)$) and avoid out-of-range spline blow-ups outside $[0, \pi/2]\text{ rad}$ (e.g., clamp or use `'pchip'`/`'makima'` on the digitized Fig. 3 table).

#### B. Steady-State Post-Processing Function

Suggested signature:

```
function out = postprocess_steadystate(sim_ss, v_tw, surface_params)

```

* **Inputs:**

  * `sim_ss` (struct or struct array from my steady-state solver):

    * `sim_ss.phi` `[rad]`: True wind angle(s).

    * `sim_ss.delta_s` `[rad]`: Sail trim angle(s).

    * `sim_ss.delta_t` `[rad]`: Front steer angle(s).

    * `sim_ss.u` `[m/s]`: Longitudinal velocity in the vehicle body frame.

    * `sim_ss.v` `[m/s]`: Lateral velocity in the vehicle body frame.

    * `sim_ss.r` `[rad/s]`: Yaw rate about $Z_v$.

    * `sim_ss.Fn` (struct or vector `[N]`): Normal tyre loads (`f`, `rr`, `rl`).

    * `sim_ss.Fy` (struct or vector `[N]`): Lateral tyre forces (`f`, `rr`, `rl`).

    * `sim_ss.dugoff_sat` (struct or logical/numeric array): Saturation indicator per wheel (e.g., $\lambda < 1$ or $\vert{}F_y\vert{} \ge \mu F_z$).

  * `v_tw` `[m/s]`: True wind speed (scalar).

  * `surface_params` (struct): Surface and vehicle limits such as `mu` `[-]`, `rollover_flag` (logical), and geometry (`a`, `b`, `l`, `t`, `h`, `hr`).

* **Outputs:**

  * `out` (struct):

    * `out.V` `[m/s]`: Total ground speed $\sqrt{u^2 + v^2}$.

    * `out.V_mg` `[m/s]`: Speed made good to windward ($V \cos\phi$, Eq. 32).

    * `out.V_mg_over_vtw` `[-]`: Dimensionless windward performance ratio $V_{mg} / v_{tw}$ (Fig. 10).

    * `out.beta` `[rad]`: Leeway / slip angle $\operatorname{atan2}(v, u)$.

    * `out.is_valid` (logical): True where neither rollover nor invalid state occurs (and optionally filtered/flagged by surface `mu`).

    * `out.any_tyre_saturated` (logical): True if any wheel reaches Dugoff saturation at that operating point.

    * `out.max_polar` (struct): Best attainable `V` and `V_mg` across `delta_s` for each `phi` (for plotting polar curves like Fig. 8a).

#### C. Transient Post-Processing / Plotting Helper

Suggested signature:

```
function plot_transient_comparison(run_linear, run_dugoff, label_str)

```

* **Inputs:**

  * `run_linear`, `run_dugoff` (structs from my time-domain runs): Fields `t` `[s]`, `X` `[m]`, `Y` `[m]`, `psi` or `phi_head` `[rad]`, `u` `[m/s]`, `v` `[m/s]`, `r` `[rad/s]`, `Fz_rl` `[N]`, `Fz_rr` `[N]`.

  * `label_str` (char/string): Case label (e.g., `'Asphalt (\mu = 0.85)'` or `'Compact Sand (\mu = 0.40)'`).

* **Outputs:**

  * Generates side-by-side comparison figures of yaw rate $r(t)$, leeway/slip $\beta(t)$, ground path $(X, Y)$, and rear wheel vertical loads $F_{z,rl}(t), F_{z,rr}(t)$ (no required return struct, or optional figure handles `figs`).

## 4. What I Need to Do (Dynamics & MATLAB Adaptation)

Because I am more familiar with the vehicle dynamics formulation and the provided MATLAB model, I will focus on the coupled equations and simulations:

1. **Inspect & align existing helper functions:** Check `tyre_model_Dugoff.m` and `get_wheel_velocities.m` to confirm exact input/output definitions and stiffness units (`Cx`, `Cy`).

2. **Adapt the model to a 3-wheel wind cart:** Modify `equations_of_motion_2.m` for a 3-wheel layout (single front wheel, free-rolling wheels, apparent wind at the sail CoE, lift/drag forces and yaw moment, and sail heeling load transfer).

3. **Set up steady-state (`fsolve`) and transient runs:**

   * Validate against Reina & Foglia's Section 3.1 benchmark case ($v_{tw} = 5\text{ m/s}$, $\phi = 60^\circ$, $\delta_s = 5^\circ$, $\delta_t = 0^\circ$) in the linear/high-grip limit.

   * Run steady-state sweeps and transient crosswind gust simulations for **asphalt** and **compact sand**, saving `.mat` datasets matching the agreed struct format.

4. **Draft technical core sections:** Write **Section 3** (Steady-State Performance, Leeway & Handling) and review technical accuracy across the paper.

## 5. What You Need to Do (Parameters, Sweeps & Report)

Since you have read the paper, you can jump straight into parameterizing the two surfaces, building the explicit functions above, and analyzing the results:

1. **Research realistic parameters for asphalt and compact sand:**

   * Document realistic values for a lightweight 3-wheel wind cart on **dry asphalt** and **compact sand** (surface friction $\mu$, rolling resistance $\mu_r$, tyre stiffnesses, and cart/sail geometry, using Reina & Foglia Table 1 as a baseline and citing relevant sources).

2. **Implement the explicit helper functions:**

   * Build `naca0012_coeffs(alpha_s)` from Figure 3 of the paper.

   * (Build `postprocess_steadystate(sim_ss, v_tw, surface_params)` and `plot_transient_comparison(run_linear, run_dugoff, label_str)` using the exact I/O specs in Section 3.) -> later zien ifv wie al klaar is met zijn deel

3. **Draft sections & polish presentation:**

   * Write **Section 1** (Introduction & Literature Context), **Section 2** (Surface Parameters & Baseline Rollover vs. Saturation Check)

   * misschien ook **Section 4** (Transient Gust Handling & Conclusions) -> later zien

   * (Format tables, figure captions, units, and references so all sections align cleanly.)

## 6. Suggested Milestones

* **Milestone 1 (Setup & Parameters):** Finalize asphalt & compact sand parameter table; implement `naca0012_coeffs` and confirm the `.mat` struct fields.

* **Milestone 2 (Validation & Baseline Runs):** Verify 3-wheel model against the paper's benchmark case; run initial steady-state and gust simulations.

* **Milestone 3 (Full Sweeps & First Drafts):** Generate final asphalt vs. compact sand figures using the post-processing functions; complete rough drafts of Sections 1–4.

* **Milestone 4 (Integration & Final Polish):** Merge drafts, check cross-references, equations, and units, and finalize the paper.