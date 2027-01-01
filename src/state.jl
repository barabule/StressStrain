const CURVE_PALETTE = NTuple{4, Float32}[
    (0.12f0, 0.47f0, 0.71f0, 1.0f0), # Blue
    (0.84f0, 0.15f0, 0.16f0, 1.0f0), # Red
    (0.17f0, 0.63f0, 0.17f0, 1.0f0), # Green
    (0.58f0, 0.40f0, 0.74f0, 1.0f0), # Purple
    (0.90f0, 0.45f0, 0.00f0, 1.0f0), # Orange
    (0.55f0, 0.34f0, 0.29f0, 1.0f0), # Brown
    (0.85f0, 0.25f0, 0.55f0, 1.0f0), # Magenta
    (0.00f0, 0.55f0, 0.55f0, 1.0f0), # Teal
    (0.50f0, 0.52f0, 0.00f0, 1.0f0), # Olive
    (0.15f0, 0.20f0, 0.60f0, 1.0f0), # Navy
    (0.65f0, 0.08f0, 0.18f0, 1.0f0), # Crimson
    (0.30f0, 0.35f0, 0.40f0, 1.0f0), # Slate
]

"""
    CurveDataset

Mutable container for a single measured stress-strain curve, its processing
parameters, computed true stress / hardening outputs, fitted hardening law,
and dirty flags for incremental recomputation.
"""
Base.@kwdef mutable struct CurveDataset
    id::Int
    name::String = "Curve 1"
    strain_rate::Float64 = 1e-3
    visible::Bool = true
    color::NTuple{4, Float32} = CURVE_PALETTE[1]

    # Raw & Base Data
    is_true_stress::Bool = false
    raw_strain::Vector{Float64}
    raw_stress::Vector{Float64}
    base_strain::Vector{Float64} = copy(raw_strain)
    base_stress::Vector{Float64} = copy(raw_stress)

    # Processing Parameters
    toein::Float64 = 0.0
    cutoff::Float64 = isempty(raw_strain) ? 0.0 : last(raw_strain)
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
    alg::Any = NelderMead()
    fit_status_text::String = ""
    max_plastic_strain::Float64 = 0.1
    spline_num_pts::Int = 5
    is_monotonic::Bool = true
    inflection_count::Int = 0

    # Dirty flags
    dirty_true_stress::Bool = true
    dirty_modulus::Bool = true
    dirty_hardening_portion::Bool = true
    dirty_fit::Bool = true
end

"""
    ImportModalState

State for the CSV/text import modal dialog.
"""
Base.@kwdef mutable struct ImportModalState
    filepath::String
    df::DataFrame
    num_cols::Int = size(df, 2)
    strain_col::Int = 1
    stress_col::Int = 2
    strain_mult::Float64 = 1.0
    stress_mult::Float64 = 1.0
    strain_rate::Float64 = 1e-3
    is_true_stress::Bool = false
    strain::Vector{Float64} = Float64.(df[:, 1])
    stress::Vector{Float64} = Float64.(df[:, 2])
    abnormal_indices::Vector{Int} = find_abnormal_points((; strain, stress))
end

"""
    ExportCardModalState

State for the solver material card export modal dialog.
"""
Base.@kwdef mutable struct ExportCardModalState
    solver::String = "LS-DYNA"
    model::String = "MAT_024"
    length_unit::String = "mm"
    time_unit::String = "s"
    mass_unit::String = "tonne"
    title::String = "Material"
    density::Float64 = 7.85
    poisson::Float64 = 0.3
    mid::Int = 1
    cid_offset::Int = 1
    viscoplastic::Bool = true
    log_strain_rate::Bool = false
    use_true_stress::Bool = false
    common_x_axis::Bool = true
    export_hardening::Bool = true
    export_true_stress_fit::Bool = true
    selected_curve_id::Int = 0
end

"""
    AppState

Top-level application state for the CImGui + ImPlot StressStrain GUI.
"""
Base.@kwdef mutable struct AppState
    material_name::String = "Material"
    datasets::Vector{CurveDataset} = CurveDataset[]
    active_dataset_idx::Int = 1
    sort_curves_ascending::Bool = true

    # Multi-rate & Physics Constraints
    joint_fit_mode::Bool = false
    sync_modulus::Bool = false
    enforce_monotonicity::Bool = true
    enforce_non_crossing::Bool = true
    inflection_penalty::Float64 = 0.0
    rate_ordering_ok::Bool = true
    min_rate_gap::Float64 = 0.0
    global_status_text::String = ""

    # Plot Visibility Toggles
    show_raw::Bool = false
    show_engineering::Bool = false
    show_true_stress::Bool = true
    show_hardening_points::Bool = true
    show_hardening_fit::Bool = true
    show_true_stress_fit::Bool = false
    show_modulus_line::Bool = true
    show_offset_line::Bool = false
    show_drag_lines::Bool = false
    show_toein::Bool = false
    plot_density::Int = 500

    # Export Settings
    export_folder::String = pwd()
    export_density::Int = 100
    export_true_stress::Bool = true
    export_hardening::Bool = true
    export_plot::Bool = true
    export_delim::Char = ','

    # Modal & Sub-editor States
    import_modal::Union{Nothing, ImportModalState} = nothing
    export_card_modal::Union{Nothing, ExportCardModalState} = nothing

    # File drop queue (populated by GLFW drop callback)
    dropped_files::Vector{String} = String[]
end

"""
    reconstructed_true_stress_curve(ds::CurveDataset, n::Int) -> Tuple{Vector{Float64}, Vector{Float64}}

Reconstruct the true stress-strain curve `(true_strain, true_stress)` from `ds.e_modulus`
and `ds.hardening_fitter`, starting at `(0.0, 0.0)`.
"""
function reconstructed_true_stress_curve(ds::CurveDataset, n::Int)
    ep = collect(LinRange(0.0, ds.max_plastic_strain, n))
    sf = collect(Float64, ds.hardening_fitter.(ep))
    et = ep .+ sf ./ ds.e_modulus
    pushfirst!(et, 0.0)
    pushfirst!(sf, 0.0)
    return (et, sf)
end

"""
    active_dataset(state::AppState) -> Union{Nothing, CurveDataset}

Return the currently selected `CurveDataset`, or `nothing` if `datasets` is empty.
"""
function active_dataset(state::AppState)
    isempty(state.datasets) && return nothing
    idx = clamp(state.active_dataset_idx, 1, length(state.datasets))
    return state.datasets[idx]
end

"""
    recompute_dataset!(ds::CurveDataset)

Incrementally recompute true stress, Young's modulus, hardening portion,
and hardening fit for `ds` according to its dirty flags.
"""
function recompute_dataset!(ds::CurveDataset;
                            enforce_monotonicity::Bool = true,
                            inflection_penalty::Float64 = 0.0)
    if ds.dirty_true_stress
        bd = (; strain = ds.base_strain, stress = ds.base_stress)
        if ds.toein > 0
            bd = toein_compensate(bd;
                cut_strain = ds.toein,
                elastic_strain_end = ds.max_elastic_range,
                e_modulus = ds.is_fixed_modulus ? ds.e_modulus : nothing)
        end
        ts = ds.is_true_stress ? bd : engineering_to_true(bd)
        if ds.cutoff > 0
            ts = cutoff(ts, ds.cutoff)
        end
        ds.true_strain = collect(Float64, ts.strain)
        ds.true_stress = collect(Float64, ts.stress)

        ds.dirty_true_stress = false
        ds.dirty_modulus = true
        ds.dirty_hardening_portion = true
    end

    if ds.dirty_modulus
        if !ds.is_fixed_modulus && length(ds.true_strain) >= 2
            ds.e_modulus = get_modulus((; strain = ds.true_strain, stress = ds.true_stress);
                                       max_strain = ds.max_elastic_range)
        end
        ds.dirty_modulus = false
        ds.dirty_hardening_portion = true
    end

    if ds.dirty_hardening_portion
        if length(ds.true_strain) >= 2
            hp = get_hardening_portion((; strain = ds.true_strain, stress = ds.true_stress),
                                       ds.e_modulus;
                                       offset = ds.hardening_offset)
            ds.hard_strain = collect(Float64, hp.strain)
            ds.hard_stress = collect(Float64, hp.stress)
            ds.max_plastic_strain = max(ds.max_plastic_strain, last(ds.hard_strain))
        else
            ds.hard_strain = Float64[]
            ds.hard_stress = Float64[]
        end
        ds.dirty_hardening_portion = false
        ds.dirty_fit = true
    end

    if ds.dirty_fit
        if length(ds.hard_strain) >= 2
            hp_data = (; strain = ds.hard_strain, stress = ds.hard_stress)
            if (ds.hardening_interpolant in PARAMETRIC_HARDENING_LAWS) ||
               (ds.hardening_interpolant in SPLINE_HARDENING_LAWS) ||
               (ds.hardening_interpolant == ISpline)
                ds.hardening_fitter = fit_constrained_hardening(
                    ds.hardening_interpolant, hp_data;
                    max_plastic_strain = ds.max_plastic_strain,
                    enforce_monotonicity = enforce_monotonicity,
                    inflection_penalty = inflection_penalty,
                    spline_num_pts = ds.spline_num_pts,
                )
            else
                ds.hardening_fitter = make_interpolant(ds.hardening_interpolant, hp_data; alg = ds.alg)
            end
            ds.fit_status_text = "E = $(ds.e_modulus) MPa, " *
                                 interpolant_label(ds.hardening_fitter, ds.hardening_interpolant)
        else
            ds.hardening_fitter = nothing
            ds.fit_status_text = "Insufficient hardening points"
        end
        ds.dirty_fit = false
    end

    return ds
end

"""
    set_hardening_param!(ds::CurveDataset, idx::Int, val::Real) -> Bool

Update parameter `idx` of `ds.hardening_fitter` (when it is a `FittedHardeningCurve`),
clamping `val` to the physical limits defined by `hardening_param_specs`, and refresh
`ds.fit_status_text` without triggering a re-fit.
"""
function set_hardening_param!(ds::CurveDataset, idx::Int, val::Real)
    fit = ds.hardening_fitter
    fit isa FittedHardeningCurve || return false
    specs = hardening_param_specs(fit.func)
    (1 <= idx <= length(fit.pmin) && idx <= length(specs)) || return false
    fval = Float64(val)
    isfinite(fval) || return false
    spec = specs[idx]
    fit.pmin[idx] = clamp(fval, spec.lb, spec.ub)
    ds.fit_status_text = "E = $(ds.e_modulus) MPa, " *
                         interpolant_label(fit, ds.hardening_interpolant)
    return true
end

"""
    validate_state!(state::AppState)

Evaluate monotonicity, inflection count, and multi-strain-rate non-crossing
diagnostics across all visible datasets in `state`.
"""
function validate_state!(state::AppState)
    valid_ds = CurveDataset[]
    for ds in state.datasets
        if ds.hardening_fitter !== nothing && ds.max_plastic_strain > 0
            grid = collect(LinRange(0.0, ds.max_plastic_strain, 100))
            ds.is_monotonic, _ = check_monotonicity(ds.hardening_fitter, grid)
            ds.inflection_count = count_inflections(ds.hardening_fitter, grid)
            ds.visible && push!(valid_ds, ds)
        else
            ds.is_monotonic = true
            ds.inflection_count = 0
        end
    end

    if length(valid_ds) >= 2
        emax = maximum(d -> d.max_plastic_strain, valid_ds)
        shared_grid = collect(LinRange(0.0, emax, 100))
        fitters = [d.hardening_fitter for d in valid_ds]
        rates = [d.strain_rate for d in valid_ds]
        state.rate_ordering_ok, state.min_rate_gap, _ = check_rate_ordering(fitters, rates, shared_grid)
    else
        state.rate_ordering_ok = true
        state.min_rate_gap = 0.0
    end

    all_mono = all(d -> d.is_monotonic, valid_ds)
    max_inf = isempty(valid_ds) ? 0 : maximum(d -> d.inflection_count, valid_ds)
    mono_str = all_mono ? "OK" : "NON-MONOTONIC"
    rate_str = state.rate_ordering_ok ? "OK" : "CROSSING ($(round(state.min_rate_gap; sigdigits=3)) MPa)"
    state.global_status_text = "Monotonic: $mono_str | Max Inflections: $max_inf | Rate Ordering: $rate_str"
    return nothing
end

"""
    sync_active_modulus!(state::AppState)

Synchronize `e_modulus` from the active dataset to all other visible datasets.
"""
function sync_active_modulus!(state::AppState)
    ads = active_dataset(state)
    (ads === nothing || ads.e_modulus <= 0) && return nothing
    for d in state.datasets
        if d !== ads && d.visible
            if d.e_modulus != ads.e_modulus || !d.is_fixed_modulus
                d.e_modulus = ads.e_modulus
                d.is_fixed_modulus = true
                d.dirty_hardening_portion = true
            end
        end
    end
    return nothing
end

"""
    update_dirty!(state::AppState)

Recompute all datasets in `state` that have pending dirty flags, optionally
performing coupled multi-rate constrained fitting, and update validation metrics.
"""
function update_dirty!(state::AppState)
    any_dirty = false
    if state.sync_modulus
        ads = active_dataset(state)
        if ads !== nothing && (ads.dirty_true_stress || ads.dirty_modulus || ads.dirty_hardening_portion || ads.dirty_fit)
            any_dirty = true
            recompute_dataset!(ads;
                               enforce_monotonicity = state.enforce_monotonicity,
                               inflection_penalty = state.inflection_penalty)
        end
        sync_active_modulus!(state)
    end

    for ds in state.datasets
        if ds.dirty_true_stress || ds.dirty_modulus || ds.dirty_hardening_portion || ds.dirty_fit
            any_dirty = true
            recompute_dataset!(ds;
                               enforce_monotonicity = state.enforce_monotonicity,
                               inflection_penalty = state.inflection_penalty)
        end
    end

    if any_dirty && state.joint_fit_mode
        joint_ds = filter(d -> d.visible && length(d.hard_strain) >= 2, state.datasets)
        if length(joint_ds) >= 2
            funcs = [d.hardening_interpolant for d in joint_ds]
            datas = [(; strain = d.hard_strain, stress = d.hard_stress) for d in joint_ds]
            rates = [d.strain_rate for d in joint_ds]
            emax = maximum(d -> d.max_plastic_strain, joint_ds)
            fitters = fit_multirate_curves(
                funcs, datas, rates;
                max_plastic_strain = emax,
                enforce_monotonicity = state.enforce_monotonicity,
                enforce_non_crossing = state.enforce_non_crossing,
                inflection_penalty = state.inflection_penalty,
                spline_num_pts = [d.spline_num_pts for d in joint_ds],
            )
            for (d, fit) in zip(joint_ds, fitters)
                d.hardening_fitter = fit
                d.fit_status_text = "E = $(d.e_modulus) MPa, " *
                                    interpolant_label(fit, d.hardening_interpolant)
            end
        end
    end

    any_dirty && validate_state!(state)
    return nothing
end
