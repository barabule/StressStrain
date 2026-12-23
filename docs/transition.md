# Transition Plan: GLMakie to CImGui + ImPlot

## 1. Executive Summary & Goals

This document outlines the plan to transition **StressStrain.jl** from its current `GLMakie`-based GUI (`src/gui.jl`, `src/data_gui.jl`, `src/bezier.jl`, `src/alternate.jl`) to an immediate-mode GUI built on **CImGui.jl** and **ImPlot.jl** (backed by `GLFW.jl` and `ModernGL.jl`).

In addition to replacing the rendering/UI layer, this transition establishes the architecture needed for the core engineering workflow:
- **Multi-dataset & multi-strain-rate support**: Import and manage multiple measured stress-strain curves (e.g., quasi-static and high-strain-rate tests for the same material).
- **Physically consistent hardening curves** for multilinear J2 plasticity material cards:
  - Monotonically increasing (or saturating to zero slope, $d\sigma / d\varepsilon_{pl} \ge 0$).
  - Minimized inflection points (smooth, non-oscillatory behavior).
  - Multi-rate consistency: curves at different strain rates must not cross, and higher strain rates must yield strictly higher (or equal) flow stress than lower strain rates ($\sigma(\varepsilon_{pl}, \dot{\varepsilon}_2) \ge \sigma(\varepsilon_{pl}, \dot{\varepsilon}_1)$ for $\dot{\varepsilon}_2 > \dot{\varepsilon}_1$).
- **Immediate, flexible interactivity**: Live parameter updates reflected on a responsive 2D ImPlot canvas, inline draggable markers (toe-in, elastic range, cutoff, Bézier control points), and unified modal dialogs instead of spawning/destroying separate `GLMakie.Screen` windows.

---

## 2. Current Architecture Audit

| File | Current Role | Transition Disposition |
| :--- | :--- | :--- |
| `src/StressStrain.jl` | Module entry, imports `GLMakie`/`Observables`, runs `launch_gui(; precompile_run=true)` in `@setup_workload` | **Update**: Replace `GLMakie`/`Observables` with `CImGui`, `ImPlot`, `GLFW`, `ModernGL`; update precompile workload (or guard GUI precompile). |
| `src/data_prep.jl` | Pure math/data utilities (`engineering_to_true`, `get_modulus`, `get_hardening_portion`, `toein_compensate`, `decimate`, `resample_curve`, `cutoff`, `find_abnormal_points`, `read_stress_strain_data`) | **Keep & Extend**: Zero `GLMakie` dependency. Fix minor bugs (e.g., `resample_curve` calling `resample(...)` on line 249 instead of `resample_curve(...)`), and add multi-curve helpers. |
| `src/hardening_laws.jl` | Analytic laws (`Swift`, `Voce`, `HockettSherby`, `StoughtonYoon`, `Hollomon`, `Bilinear`, `SwiftVoce`, `RambergOsgood`) + `make_interpolant` + `interpolant_label` | **Keep & Extend**: Zero `GLMakie` dependency. Add constrained/multi-rate fitting, monotonicity/inflection checks, and rate-dependent evaluation. |
| `src/stress_strain_types.jl` | Draft `IncrementalRegressor`, `StressStrainCurve` (not included in module) | **Refactor / Replace**: Replace with clean typed state structs for the CImGui app (`CurveDataset`, `AppState`, `ImportState`, `BezierState`). |
| `src/gui.jl` | Main `GLMakie` window, `CURVEDATA::Dict{Symbol, Any}`, `Observable` callbacks, sidebar blocks, `IntervalSlider`, `export_data` | **Replace**: Split into `src/state.jl`, `src/ui/main_window.jl`, `src/ui/plot_view.jl`, `src/ui/controls.jl`, `src/export.jl`. |
| `src/data_gui.jl` | Separate `GLMakie.Screen` for CSV import, column selection, multipliers, `Clean!`, relaunches `launch_gui` | **Replace**: Convert into a CImGui modal popup (`src/ui/import_modal.jl`) that adds a dataset directly into `AppState` without restarting the app. |
| `src/bezier.jl` | `CubicPiecewiseBezier` submodule with blocking `GLMakie.Screen` (`wait(fig.scene)`) and custom mouse picking | **Replace**: Keep pure Bézier math (`cubic_bezier_point`, `piecewise_cubic_bezier`, `move_control_vertices!`, `add_bezier_segment!`, `remove_bezier_segment!`) and render directly in ImPlot via `ImPlot.DragPoint` (`src/ui/bezier_editor.jl`). |
| `src/alternate.jl` | Prototype for draggable vertical lines (`toein`, `elastic_range`, `cutoff`) | **Absorb**: Implemented natively in the main ImPlot canvas using `ImPlot.DragLineX`. |

---

## 3. Dependency Changes (`Project.toml`)

### Remove
- `GLMakie`
- `Observables`

### Add
- `CImGui` (Julia wrapper for Dear ImGui)
- `ImPlot` (Julia wrapper for ImPlot 2D plotting)
- `GLFW` (windowing, OpenGL context, and `GLFW.SetDropCallback` for file drag-and-drop)
- `ModernGL` (OpenGL backend support for `:GlfwOpenGL3`)
- **File Dialogs (Recommended)**: `NativeFileDialog` (or pure-ImGui file browser fallback) so users can open/save files without relying solely on drag-and-drop.
- **PNG Plot Export**: Since `GLMakie` will be removed, `export_data` can no longer use `GLMakie.Screen` + `save()`. Options:
  1. **Recommended**: Use `CairoMakie` (lightweight headless vector/PNG rendering, no OpenGL/window overhead) or `Plots`/`GR` if publication-quality PNGs are desired.
  2. **Alternative**: Read back the OpenGL framebuffer of the ImPlot region (`glReadPixels` + `PNGFiles.jl`) for a WYSIWYG screenshot export.

### Keep Unchanged
`CSV`, `DataFrames`, `DataInterpolations`, `DelimitedFiles`, `LinearAlgebra`, `Optim`, `PrecompileTools`, `RegularizationTools`, `StaticArrays`.

---

## 4. Target Architecture & State Management

In `GLMakie`, state was scattered across a `Dict{Symbol, Any}` (`CURVEDATA`) and widget `Observable`s, requiring manual synchronization flags (`:recompute_modulus`, `:recompute_true_stress`, etc.).

In **CImGui**, the UI is rendered every frame from a single source of truth. We will replace `CURVEDATA` with strongly-typed, reactive-on-dirty structs:

### 4.1 Core Data & State Structs (`src/state.jl`)

```julia
@kwdef mutable struct CurveDataset
    id::Int
    name::String = "Curve 1"
    strain_rate::Float64 = 1e-3          # s^-1 (used for ordering & non-crossing checks)
    visible::Bool = true
    color::NTuple{4, Float32} = (0.1f0, 0.4f0, 0.8f0, 1.0f0)

    # Raw & Base Data
    is_true_stress::Bool = false
    raw_strain::Vector{Float64}
    raw_stress::Vector{Float64}
    base_strain::Vector{Float64}
    base_stress::Vector{Float64}

    # Processing Parameters
    toein::Float64 = 0.0
    cutoff::Float64 = 0.0
    max_elastic_range::Float64 = 1e-3
    e_modulus::Float64 = 1.0
    is_fixed_modulus::Bool = false
    hardening_offset::Float64 = 2e-3

    # Resampling
    resampler::Any = LinearInterpolation
    resample_density::Int = 100
    bspline_degree::Int = 3
    bspline_num_pts::Int = 4

    # Computed Outputs
    true_strain::Vector{Float64} = Float64[]
    true_stress::Vector{Float64} = Float64[]
    hard_strain::Vector{Float64} = Float64[]
    hard_stress::Vector{Float64} = Float64[]

    # Fitting
    hardening_interpolant::Any = Swift
    hardening_fitter::Any = nothing
    fit_params::Vector{Float64} = Float64[]
    fit_status_text::String = ""
    max_plastic_strain::Float64 = 0.1

    # Dirty flags (only recompute what changed)
    dirty_true_stress::Bool = true
    dirty_modulus::Bool = true
    dirty_hardening_portion::Bool = true
    dirty_fit::Bool = true
end
```

```julia
@kwdef mutable struct AppState
    material_name::String = "Material"
    datasets::Vector{CurveDataset} = CurveDataset[]
    active_dataset_idx::Int = 1

    # Multi-rate / Global Fitting Settings
    joint_fit_mode::Bool = false          # Fit all visible curves together with rate constraints
    enforce_monotonicity::Bool = true     # dσ/dε_pl >= 0
    enforce_non_crossing::Bool = true     # σ(ε, rate_high) >= σ(ε, rate_low)
    inflection_penalty::Float64 = 0.0     # Regularization weight on sign changes of d²σ/dε²

    # Plot Visibility Toggles
    show_raw::Bool = true
    show_engineering::Bool = true
    show_true_stress::Bool = true
    show_hardening_points::Bool = true
    show_hardening_fit::Bool = true
    show_modulus_line::Bool = true
    show_offset_line::Bool = true
    show_drag_lines::Bool = true          # Draggable toein / elastic_range / cutoff
    plot_density::Int = 500

    # Export Settings
    export_folder::String = pwd()
    export_density::Int = 100
    export_true_stress::Bool = true
    export_hardening::Bool = true
    export_plot::Bool = true

    # Sub-editor / Modal States
    import_modal::Union{Nothing, ImportModalState} = nothing
    bezier_edit_active::Bool = false
    bezier_state::Union{Nothing, BezierEditState} = nothing

    # File drop queue (populated by GLFW drop callback, consumed on main loop)
    dropped_files::Vector{String} = String[]
end
```

### 4.2 Dirty-Flag Pipeline
Instead of ad-hoc `recompute_data!(D)` toggles inside every callback, a single `update_dirty!(state::AppState)` function runs once per frame before rendering:
1. If `ds.dirty_true_stress`: apply toe-in compensation, engineering-to-true conversion, and cutoff -> mark `dirty_modulus`, `dirty_hardening_portion`.
2. If `ds.dirty_modulus` and `!ds.is_fixed_modulus`: recompute `e_modulus` via `get_modulus` -> mark `dirty_hardening_portion`.
3. If `ds.dirty_hardening_portion`: extract `(hard_strain, hard_stress)` via `get_hardening_portion` -> mark `dirty_fit`.
4. If `ds.dirty_fit` (or any dataset dirty in `joint_fit_mode`): run single-curve or joint multi-rate fitting, evaluate diagnostics (monotonicity, inflection count, crossing check), and update `fit_status_text`.

---

## 5. UI & Plotting Layout (CImGui + ImPlot)

The entire application runs in **one GLFW window** using `CImGui.set_backend(:GlfwOpenGL3)` and `ImPlot.CreateContext()`.

### 5.1 Main Window Layout
Use a full-viewport dockspace or fixed-proportion child regions:
1. **Top Menu Bar (`BeginMainMenuBar`)**:
   - `File`: Open CSV/TXT (via native dialog), Export All Curves, Exit.
   - `View`: Toggle plot layers (Raw, True Stress, Hardening Points, Hardening Fit, Modulus, Offset, Drag Lines).
   - `Fitting`: Toggle Joint Multi-Rate Mode, Monotonicity & Non-Crossing Constraints.
2. **Left Panel — Curve Manager & Material Overview**:
   - Material name input (`InputText`).
   - List of loaded `CurveDataset`s (`Selectable` rows with visibility checkbox, color swatch, and strain rate $\dot{\varepsilon}$ input).
   - Buttons: `+ Import`, `Duplicate`, `Remove`, `Reset Base Data`.
   - Active dataset properties: `Data is true stress` checkbox, `Strain rate [1/s]` `InputDouble`.
3. **Center Panel — Interactive 2D Plot (`ImPlot.BeginPlot`)**:
   - Renders all `visible` datasets (color-coded by curve).
   - **Direct Plot Interactivity** (for the active dataset):
     - `ImPlot.DragLineX` for `toein` (black dashed), `max_elastic_range` (green dashed), and `cutoff` (red dashed). Dragging immediately updates the dataset's dirty flags and re-renders on the next frame.
     - **Inline Bézier Mode**: When `bezier_edit_active` is enabled for the active curve, render the control polygon and `ImPlot.DragPoint` handles directly on the main plot (with Shift+Click or `'a'`/`'d'` keys to add/remove segments), eliminating the need for a separate blocking window.
   - Zoom/pan/box-select/fit-to-axes provided out of the box by ImPlot.
   - Live diagnostic overlay/badges if a fitted curve violates monotonicity, has excess inflections, or crosses another strain-rate curve.
4. **Right Panel — Processing, Fitting & Export (`CollapsingHeader`s)**:
   - **True Stress & Resampling**: Resampler combo (`Linear`, `Hollomon`, `CSplines`, `BSpline`, `Akima`, `Moving Average`, `Reg Smooth`, `RambergOsgoodAlt`), BSpline degree/points `InputInt`/`SliderInt`, target sample count, `Resample` button, `Manual Bézier Fit` toggle, `Reset`.
   - **E-Modulus & Offset**: `DragFloat`/`SliderFloat` + `InputDouble` for `E [MPa]`, `Fix Modulus` checkbox, `Elastic Range` slider, `Hardening Offset` slider.
   - **Hardening Fit**: Method combo (`Linear`, `Akima`, `BSplineApprox`, `PCHIPInterpolation`, `Bilinear`, `Swift`, `Voce`, `HockettSherby`, `StoughtonYoon`, `Swift+Voce`), Extrapolation max plastic strain, Monotonicity / Inflection / Rate-ordering constraint controls.
   - **Export**: Output folder selector, sample count, checkboxes (`True Stress`, `Hardening`, `Plot PNG`), `Export Active` / `Export All` (exports individual CSVs + combined multi-rate material card table).
5. **Bottom Status Bar**:
   - Displays active dataset's `E` modulus, fitted parameters (`interpolant_label`), and validation status (e.g., `Monotonic: OK | Inflections: 0 | Rate Ordering: OK`).

### 5.2 Import Modal (`BeginPopupModal("Import Data")`)
Triggered by dragging and dropping a file onto the GLFW window (`GLFW.SetDropCallback`) or clicking `+ Import`:
- Displays detected columns, `Strain Column` / `Stress Column` combos or `SliderInt`, `Strain Multiplier` / `Stress Multiplier` inputs, `Strain Rate [1/s]` input, and `Is True Stress` checkbox.
- Embedded `ImPlot.BeginPlot` preview showing the parsed curve and highlighting `abnormal_indices` in red.
- `Clean Abnormal Points` button (in-place cleanup).
- `Import` button appends a new `CurveDataset` to `state.datasets` and closes the modal; `Cancel` discards.

---

## 6. Hardening Fitting & Physics Constraints Roadmap

To fulfill the multi-curve and physical-property requirements, `src/hardening_laws.jl` should be extended alongside the UI transition:

1. **Monotonicity & Inflection Diagnostics**:
   - Add `check_monotonicity(f, eps_grid)` ($f'(\varepsilon) \ge 0$ across the evaluation + extrapolation range).
   - Add `count_inflections(f, eps_grid)` (number of sign changes in $f''(\varepsilon)$).
2. **Constrained Single-Curve Fitting**:
   - Enforce parameter bounds in `make_interpolant` so analytic laws remain physically valid (e.g., $K, n, \sigma_0, R_{sat}, \zeta \ge 0$).
   - Add optional soft/hard penalty terms in the `Optim.jl` objective for negative slope ($f'(\varepsilon) < 0$) and curvature sign flips ($f''(\varepsilon)$ oscillations) when fitting flexible models (`SwiftVoce`, `StoughtonYoon`, `BSplineApprox`).
   - Prefer `PCHIPInterpolation` for non-parametric monotonic interpolation of monotonic data.
3. **Multi-Strain-Rate Joint Fitting**:
   - Sort active datasets by `strain_rate`: $\dot{\varepsilon}_1 < \dot{\varepsilon}_2 < \dots < \dot{\varepsilon}_k$.
   - Support **shared-shape + rate-scaling** models (e.g., Johnson-Cook / Cowper-Symonds multiplicative scaling $\sigma(\varepsilon_{pl}, \dot{\varepsilon}) = \sigma_{ref}(\varepsilon_{pl}) \cdot g(\dot{\varepsilon})$, or rate-interpolated parameter families) OR **coupled constrained optimization** across all $k$ curves where the objective minimizes total residual $\sum_i \|\sigma_i - \hat{\sigma}_i\|^2$ subject to:
     - Monotonicity for each curve $i$.
     - Non-crossing & rate ordering: $\hat{\sigma}_{i+1}(\varepsilon) - \hat{\sigma}_i(\varepsilon) \ge \delta \ge 0$ on a dense plastic-strain grid $[0, \varepsilon_{max}]$.

---

## 7. Phased Implementation Plan

### Phase 1: Dependencies & Headless Core Cleanup
- Update `Project.toml`: remove `GLMakie` and `Observables`; add `CImGui`, `ImPlot`, `GLFW`, `ModernGL` (and `CairoMakie` or `PNGFiles` for plot export).
- Fix `resample` -> `resample_curve` typo in `src/data_prep.jl`.
- Create `src/state.jl` with `CurveDataset`, `AppState`, `ImportModalState`, `BezierEditState`, and `update_dirty!`.
- Ensure `Pkg.test()` passes all existing `data_prep` tests without any GUI dependency.

### Phase 2: Minimal CImGui + ImPlot Window & Main Loop
- Create `src/ui/app.jl` implementing `launch_gui(data=nothing; ...)`:
  - `CImGui.set_backend(:GlfwOpenGL3)`, `CImGui.CreateContext()`, `ImPlot.CreateContext()`.
  - Register `GLFW.SetDropCallback` to push dropped file paths into `state.dropped_files`.
  - Render a single-curve `ImPlot.BeginPlot` with raw, true stress, hardening points, and fitted curve.
- Update `@setup_workload` in `src/StressStrain.jl` so precompilation does not hang or fail in headless CI.

### Phase 3: Full Controls, Direct Plot Interaction & Inline Bézier
- Implement `src/ui/controls.jl` (Curve Manager, Overview, Resampling, E-Modulus, Hardening Fit, Export panels).
- Implement `ImPlot.DragLineX` for `toein`, `max_elastic_range`, and `cutoff` directly on the main plot.
- Port `src/bezier.jl` UI to `src/ui/bezier_editor.jl` using `ImPlot.DragPoint` (preserving `cubic_bezier_point`, `piecewise_cubic_bezier`, `move_control_vertices!`, `add_bezier_segment!`, `remove_bezier_segment!`).
- Implement `src/ui/import_modal.jl` replacing `src/data_gui.jl`.

### Phase 4: Multi-Curve & Strain-Rate Constrained Fitting
- Enable importing and managing multiple `CurveDataset`s in `AppState`, each with a `strain_rate`.
- Implement monotonicity, inflection-count, and non-crossing diagnostics in `src/hardening_laws.jl`.
- Implement coupled multi-rate constrained fitting and display live validation status in the UI.
- Update `src/export.jl` to export per-curve CSVs, combined multi-rate material card CSVs, and PNG plots.

### Phase 5: Cleanup & Verification
- Remove legacy `GLMakie` files (`src/gui.jl`, `src/data_gui.jl`, `src/alternate.jl`, `src/window_test.jl`, `src/experimental.jl`).
- Add unit tests in `test/hardening_tests.jl` for:
  - `CurveDataset` dirty-flag recomputation pipeline.
  - Monotonicity and non-crossing constraint enforcement across multiple strain rates.
  - Piecewise Bézier segment add/remove/move geometry.
- Update `README.md` with new screenshots and multi-curve / CImGui usage instructions.
