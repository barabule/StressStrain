# Data Preparation Pipeline & Hardening Models

This document describes how **StressStrain (`ssfit`)** transforms raw stress–strain measurements into a fitted hardening curve and reconstructed true stress–strain curve, and compares the available **analytic (parametric)** and **parameterless (non-parametric)** fitting models.

---

## 1. Data Preparation & Transformation Pipeline

Each imported curve is stored in a `CurveDataset` and processed incrementally via `recompute_dataset!` (`src/state.jl`) using pure functions in `src/data_prep.jl` and `src/hardening_laws.jl`.

```
Raw Data (CSV/TXT)
  │  ImportModalState: column mapping, multipliers, clean_import_data!, resampling
  ▼
Base Curve (base_strain, base_stress)
  │  toein_compensate (optional, if toein > 0)
  │  engineering_to_true (if is_true_stress == false)
  │  cutoff (optional, if cutoff > 0)
  ▼
True Stress–Strain (true_strain, true_stress)
  │  get_modulus (unless is_fixed_modulus == true)
  ▼
Young's Modulus E
  │  get_hardening_portion: ε_pl = ε_true - σ_true / E > hardening_offset
  ▼
Hardening Data (hard_strain, hard_stress)
  │  fit_constrained_hardening / fit_joint_hardening!
  ▼
Fitted Hardening Law σ_f(ε_pl)
  │  reconstructed_true_stress_curve: ε_true,fit = ε_pl + σ_f(ε_pl) / E
  ▼
Fitted True Stress–Strain Curve
```

### Stage-by-Stage Breakdown

1. **Raw Import & Resampling (`ImportModalState`, `clean_import_data!`)**
   - Reads delimited text/CSV files into `raw_strain` and `raw_stress`, applying user-selected column indices and unit multipliers.
   - Records the test strain rate (`strain_rate` in $\text{s}^{-1}$) and whether the input is already true stress (`is_true_stress`).
   - Abnormal points (e.g., non-monotonic spikes or duplicates) can be flagged and removed via `find_abnormal_points`.
   - Optional resampling/smoothing (`LinearInterpolation`, `CubicSpline`, `BSplineApprox`, `moving_average`, `RegularizationSmooth`, etc.) produces the working `base_strain` and `base_stress` vectors.

2. **Toe-in Compensation (`toein_compensate`)**
   - When `toein > 0`, points with strain below `toein` are discarded. This is usefull if the initial slope of the elastic portion is lower than the actual elastic modulus. This can happen if e.g. the gripper slips at the start of a tensile pull. The toe-in compensation cuts the initial strain from the curve, then shifts the rest of it until it goes through the origin. Stress values are not modified.
   - A linear elastic slope is fitted over `[toein, max_elastic_range]` (or taken from `e_modulus` if `is_fixed_modulus = true`).
   - Strain values are shifted so the extrapolated elastic line passes through $(0, 0)$, and $(0, 0)$ is prepended.

3. **True Stress–Strain Conversion & Cutoff (`engineering_to_true`, `cutoff`)**
   - If `is_true_stress == false`, engineering strain $\varepsilon_{\text{eng}}$ and engineering stress $\sigma_{\text{eng}}$ are converted to true values:
     $$\varepsilon_{\text{true}} = \ln(1 + \varepsilon_{\text{eng}}), \qquad \sigma_{\text{true}} = \sigma_{\text{eng}}(1 + \varepsilon_{\text{eng}})$$
   - This is the basis for fitting!
   - If `cutoff > 0`, points beyond `cutoff` are truncated (typically to exclude post-necking localization or fracture), producing `true_strain` and `true_stress`.

4. **Young's Modulus Estimation (`get_modulus`, `bracket_modulus`)**
   - If `is_fixed_modulus == false`, $E$ is estimated by least-squares regression through the origin over $0 \le \varepsilon_{\text{true}} \le \text{max\_elastic\_range}$, clamped within the secant bounds `[Emin, Emax]` from `bracket_modulus`.
   - If **Sync** (`sync_modulus`) is enabled, the active dataset's $E$ is propagated to all visible datasets. Use this option when fitting multiple strain rate curves for metals. Typically metal material models (mat_24 in ls-dyna for example) assume a constant elastic modulus across all strain rates. Plastics tend to have increasing E moduli with strain rate due to viscoelasticity.

5. **Hardening Portion Extraction (`get_hardening_portion`)**
   - For each point $(\varepsilon_{\text{true}}, \sigma_{\text{true}})$, elastic strain is subtracted:
     $$\varepsilon_{\text{pl}} = \varepsilon_{\text{true}} - \frac{\sigma_{\text{true}}}{E}$$
   - Points with $\varepsilon_{\text{pl}} > \text{hardening\_offset}$ (default `2e-3`) are retained and sorted by $\varepsilon_{\text{pl}}$ into `hard_strain` and `hard_stress`.

6. **Hardening Curve Fitting (`fit_constrained_hardening`, `fit_joint_hardening!`)**
   - Fits $\sigma_f(\varepsilon_{\text{pl}})$ to `(hard_strain, hard_stress)` over $[0, \text{max\_plastic\_strain}]$ using `Optim.NelderMead`.
   - Supports optional physics constraints:
     - **Enforce Monotonicity**: penalizes negative slopes ($d\sigma_f/d\varepsilon_{\text{pl}} < 0$), or guarantees monotonicity by construction (`ISpline`, non-negative knot increments).
     - **Inflection Penalty**: `inflection_penalty` adds a second-difference smoothness term to suppress oscillations.
     - **Joint Multi-Rate Mode** (`joint_fit_mode` + `enforce_non_crossing`): fits all visible curves simultaneously and penalizes rate-order violations ($\sigma(\varepsilon_{\text{pl}}, \dot{\varepsilon}_{\text{high}}) < \sigma(\varepsilon_{\text{pl}}, \dot{\varepsilon}_{\text{low}})$). For some fitting models (ISPline) non-crossing is enforced by construction.

7. **Reconstructed True Stress–Strain Curve (`reconstructed_true_stress_curve`)**
   - Evaluates $\sigma_f(\varepsilon_{\text{pl}})$ on a uniform plastic-strain grid $\varepsilon_{\text{pl}} \in [0, \text{max\_plastic\_strain}]$ and reconstructs total true strain:
     $$\varepsilon_{\text{true,fit}} = \varepsilon_{\text{pl}} + \frac{\sigma_f(\varepsilon_{\text{pl}})}{E}$$
   - Prepends $(0, 0)$ to represent the linear elastic region from the origin to the yield point $( \sigma_f(0)/E, \sigma_f(0) )$.

---

## 2. Fitting Models: Analytic vs. Parameterless

### Analytic (Parametric) Hardening Laws

Defined in `PARAMETRIC_HARDENING_LAWS` (`src/hardening_laws.jl`), these models fit a closed-form constitutive equation with non-negative parameters (`lb >= 0`):

| Model | Equation $\sigma(\varepsilon_{\text{pl}})$ | Parameters | Characteristics |
| :--- | :--- | :--- | :--- |
| **`Bilinear`** | $\sigma_y + E_{\text{tan}}\,\varepsilon_{\text{pl}}$ | $\sigma_y, E_{\text{tan}}$ (2) | Constant tangent modulus; simple baseline |
| **`Swift`** | $K(\varepsilon_0 + \varepsilon_{\text{pl}})^n$ | $K, \varepsilon_0, n$ (3) | Power-law hardening; unbounded growth at large strain |
| **`Voce`** | $\sigma_0 + R_{\text{sat}}\left(1 - e^{-\zeta\,\varepsilon_{\text{pl}}}\right)$ | $\sigma_0, R_{\text{sat}}, \zeta$ (3) | Exponential saturation toward $\sigma_0 + R_{\text{sat}}$ |
| **`HockettSherby`** | $A - B\,e^{-C\,\varepsilon_{\text{pl}}^H}$ | $A, B, C, H$ (4) | Generalized saturation law with shape exponent $H$ |
| **`StoughtonYoon`** | $A - B\,e^{-C\,\varepsilon_{\text{pl}}^m} + D\,\varepsilon_{\text{pl}}$ | $A, B, C, m, D$ (5) | Saturation plus linear hardening term $D\varepsilon_{\text{pl}}$ |
| **`SwiftVoce`** | $w_1 K(\varepsilon_0 + \varepsilon_{\text{pl}})^n + w_2\left[\sigma_0 + R_{\text{sat}}(1 - e^{-\zeta\,\varepsilon_{\text{pl}}})\right]$ | $w_1, w_2, K, \varepsilon_0, n, \sigma_0, R_{\text{sat}}, \zeta$ (8) | Weighted blend of Swift and Voce; captures both initial and large-strain behavior |

**When to use analytic laws:**
- Best when you need smooth, physically motivated extrapolation beyond the necking/cutoff strain.
- Low parameter count resists overfitting noisy experimental data.
- May underfit materials with inflectional or multi-stage hardening (e.g., TRIP/TWIP steels or polymers).

---

### Parameterless (Non-Parametric / Spline) Models

Defined via `SPLINE_HARDENING_LAWS` and `ISpline` (`src/hardening_laws.jl`), these models do not assume a fixed global constitutive formula. Instead, they optimize knot/basis values over `spline_num_pts` evenly spaced points across $[0, \max(\text{hard\_strain})]$:

| Model | Representation | Continuity | Extrapolation ($\varepsilon_{\text{pl}} > x_{\text{last}}$) |
| :--- | :--- | :--- | :--- |
| **`LinearInterpolation`** (`Linear`) | Piecewise linear through optimized knot values $(x_k, y_k)$ | $C^0$ | Linear with `end_slope = max(0, slope_at_end)` |
| **`PCHIPInterpolation`** (`PCHIP`) | Shape-preserving piecewise cubic Hermite spline through $(x_k, y_k)$ | $C^1$ | Linear with `end_slope = max(0, derivative_at_end)` |
| **`BSplineApprox`** | B-spline approximation through $(x_k, y_k)$ | $C^2$ (cubic) | Linear with `end_slope = max(0, derivative_at_end)` |
| **`ISpline`** (`I-Spline`) | $\sigma(\varepsilon_{\text{pl}}) = \sigma_y + \sum_j c_j I_j(\varepsilon_{\text{pl}})$ with $\sigma_y \ge 0,\; c_j \ge 0$ (Ramsay's monotone cubic I-spline basis, $k=3$) | $C^2$ | Constant saturation ($\sigma_y + \sum_j c_j$, since $I_j = 1$ past the last breakpoint) |

**When to use parameterless models:**
- Best when experimental curves exhibit complex shapes (e.g., yield plateau, S-shaped hardening, or multi-stage inflection) that analytic laws cannot match closely.
- `spline_num_pts` controls flexibility: fewer points act as a smoother, while more points follow local curvature closely.
- `ISpline` guarantees monotonicity ($d\sigma/d\varepsilon_{\text{pl}} \ge 0$) by construction; `Linear`, `PCHIP`, and `BSplineApprox` enforce monotonicity via non-negative knot increments and slope penalties during optimization, and clamp extrapolation slopes to $\ge 0$ (`FittedSplineHardening`).
