const FIT_OPTIONS = [
    ("Swift", Swift),
    ("Voce", Voce),
    ("HockettSherby", HockettSherby),
    ("StoughtonYoon", StoughtonYoon),
    ("Swift+Voce", SwiftVoce),
    ("Linear", LinearInterpolation),
    ("PCHIP", PCHIPInterpolation),
    ("I-Spline", ISpline),
    ("BSplineApprox", BSplineApprox),
    ("Bilinear", Bilinear),
]

const RESAMPLE_OPTIONS = [
    ("Linear", LinearInterpolation),
    ("Hollomon", Hollomon),
    ("CSplines", CubicSpline),
    ("BSpline", BSplineApprox),
    ("Quadratic", QuadraticSpline),
    ("Akima", AkimaInterpolation),
    ("Moving Average", moving_average),
    ("Reg Smooth", RegularizationSmooth),
    ("RambergOsgoodAlt", RamberOsgoodAlternativeReparametrized),
]

function _input_text_string(label::String, str::String; buf_size::Int = 256)
    buf = Vector{UInt8}(undef, buf_size)
    fill!(buf, 0x00)
    ncopy = min(ncodeunits(str), buf_size - 1)
    copyto!(buf, 1, codeunits(str), 1, ncopy)
    changed = CImGui.InputText(label, pointer(buf), buf_size)
    new_str = unsafe_string(pointer(buf))
    return (changed, new_str)
end

const _VIEW_TOGGLES = (
    ("Raw Data", :show_raw),
    ("Engineering Data", :show_engineering),
    ("True Stress", :show_true_stress),
    ("Hardening Points", :show_hardening_points),
    ("Hardening Fit", :show_hardening_fit),
    ("True Stress Fit", :show_true_stress_fit),
    ("Modulus Line", :show_modulus_line),
    ("Offset Line", :show_offset_line),
    ("Interactive Drag Lines", :show_drag_lines),
    ("Toe-in Line", :show_toein),
)

function render_menu_bar!(state::AppState)
    if CImGui.BeginMainMenuBar()
        if CImGui.BeginMenu("File")
            if CImGui.MenuItem("Load File...")
                path = NativeFileDialog.pick_file(; filterlist = "csv,txt,dat")
                _force_c_locale!()
                !isempty(path) && open_import_modal!(state, path)
            end
            if CImGui.MenuItem("Export All Curves")
                for ds in state.datasets
                    export_dataset_csv(ds, state.export_folder, state.export_density, state.export_delim;
                                       export_true = state.export_true_stress,
                                       export_hardening = state.export_hardening)
                end
            end
            CImGui.EndMenu()
        end
        if CImGui.BeginMenu("View")
            for (lbl, fld) in _VIEW_TOGGLES
                val_ref = Ref{Bool}(getfield(state, fld))
                if CImGui.MenuItem(lbl, "", val_ref)
                    setfield!(state, fld, val_ref[])
                end
            end
            CImGui.EndMenu()
        end
        if CImGui.BeginMenu("Fitting")
            for (lbl, fld) in (
                ("Joint Multi-Rate Mode", :joint_fit_mode),
                ("Enforce Monotonicity", :enforce_monotonicity),
                ("Enforce Non-Crossing", :enforce_non_crossing),
            )
                val_ref = Ref{Bool}(getfield(state, fld))
                if CImGui.MenuItem(lbl, "", val_ref)
                    setfield!(state, fld, val_ref[])
                    for ds in state.datasets
                        ds.dirty_fit = true
                    end
                end
            end
            CImGui.EndMenu()
        end
        CImGui.EndMainMenuBar()
    end
    return nothing
end

const _EXPORT_STATUS = Ref("")

function _render_accent_palette_popup!(ds::CurveDataset, popup_id::String)
    if CImGui.BeginPopup(popup_id)
        CImGui.Text("Accent Color")
        CImGui.Separator()
        for (idx, col) in enumerate(CURVE_PALETTE)
            CImGui.PushID(idx)
            is_curr = ds.color == col
            if is_curr
                CImGui.PushStyleVar(CImGui.ImGuiStyleVar_FrameBorderSize, 2.0f0)
                CImGui.PushStyleColor(CImGui.ImGuiCol_Border, CImGui.ImVec4(0.0f0, 0.0f0, 0.0f0, 1.0f0))
            end
            if CImGui.ColorButton("##pal", col, CImGui.ImGuiColorEditFlags_NoTooltip, CImGui.ImVec2(22, 22))
                ds.color = col
                CImGui.CloseCurrentPopup()
            end
            if is_curr
                CImGui.PopStyleColor()
                CImGui.PopStyleVar()
            end
            CImGui.PopID()
            if idx % 6 != 0 && idx != length(CURVE_PALETTE)
                CImGui.SameLine()
            end
        end
        if CImGui.Button("...", CImGui.ImVec2(22, 22))
            CImGui.OpenPopup("custom_color_picker")
        end
        if CImGui.IsItemHovered()
            CImGui.SetTooltip("Custom color...")
        end
        if CImGui.BeginPopup("custom_color_picker")
            col_arr = Float32[ds.color[1], ds.color[2], ds.color[3], ds.color[4]]
            if CImGui.ColorPicker4("##accent_picker", col_arr, CImGui.ImGuiColorEditFlags_AlphaBar)
                ds.color = (col_arr[1], col_arr[2], col_arr[3], col_arr[4])
            end
            CImGui.EndPopup()
        end
        CImGui.EndPopup()
    end
    return nothing
end

function move_dataset!(state::AppState, from_idx::Int, to_idx::Int)
    n = length(state.datasets)
    (1 <= from_idx <= n && 1 <= to_idx <= n && from_idx != to_idx) || return false
    state.datasets[from_idx], state.datasets[to_idx] = state.datasets[to_idx], state.datasets[from_idx]
    if state.active_dataset_idx == from_idx
        state.active_dataset_idx = to_idx
    elseif state.active_dataset_idx == to_idx
        state.active_dataset_idx = from_idx
    end
    return true
end

function sort_datasets!(state::AppState)
    length(state.datasets) > 1 || return false
    ads = active_dataset(state)
    asc = state.sort_curves_ascending
    sort!(state.datasets; by = d -> (asc ? d.strain_rate : -d.strain_rate, d.name))
    if ads !== nothing
        idx = findfirst(d -> d === ads, state.datasets)
        idx !== nothing && (state.active_dataset_idx = idx)
    end
    state.sort_curves_ascending = !asc
    return true
end

function render_left_panel!(state::AppState)
    CImGui.Text("Material Overview")
    changed, new_mat = _input_text_string("Material", state.material_name)
    changed && (state.material_name = new_mat)

    CImGui.Separator()
    CImGui.Text("Loaded Curves ($(length(state.datasets)))")
    if length(state.datasets) > 1
        CImGui.SameLine()
        sort_lbl = state.sort_curves_ascending ? "Sort ^" : "Sort v"
        if CImGui.SmallButton(sort_lbl)
            sort_datasets!(state)
        end
    end

    n_curves = length(state.datasets)
    pending_move = nothing
    for i in eachindex(state.datasets)
        ds = state.datasets[i]
        is_selected = (i == state.active_dataset_idx)
        can_up = is_selected && n_curves > 1 && i > 1
        can_down = is_selected && n_curves > 1 && i < n_curves
        num_btns = Int(can_up) + Int(can_down)

        CImGui.PushID(ds.id)
        vis_ref = Ref{Bool}(ds.visible)
        if CImGui.Checkbox("##vis", vis_ref)
            ds.visible = vis_ref[]
        end
        CImGui.SameLine()
        if CImGui.ColorButton("##col", ds.color,
                              CImGui.ImGuiColorEditFlags_NoTooltip | CImGui.ImGuiColorEditFlags_NoDragDrop,
                              CImGui.ImVec2(14, 14))
            state.active_dataset_idx = i
            CImGui.OpenPopup("curve_palette_popup")
        end
        _render_accent_palette_popup!(ds, "curve_palette_popup")
        CImGui.SameLine()
        label = "$(ds.name) ($(round(ds.strain_rate; sigdigits=2))/s)"
        if num_btns > 0
            avail_w = CImGui.GetContentRegionAvail().x
            btn_w = CImGui.GetFrameHeight()
            sel_w = max(40.0f0, avail_w - num_btns * (btn_w + 4.0f0))
            if CImGui.Selectable(label, is_selected, 0, CImGui.ImVec2(sel_w, 0.0f0))
                state.active_dataset_idx = i
            end
        else
            if CImGui.Selectable(label, is_selected)
                state.active_dataset_idx = i
            end
        end
        if can_up
            CImGui.SameLine()
            if CImGui.ArrowButton("##up", CImGui.lib.ImGuiDir_Up)
                pending_move = (i, i - 1)
            end
        end
        if can_down
            CImGui.SameLine()
            if CImGui.ArrowButton("##down", CImGui.lib.ImGuiDir_Down)
                pending_move = (i, i + 1)
            end
        end
        CImGui.PopID()
    end
    if pending_move !== nothing
        move_dataset!(state, pending_move[1], pending_move[2])
    end

    CImGui.Separator()
    if CImGui.Button("Load File...")
        path = NativeFileDialog.pick_file(; filterlist = "csv,txt,dat")
        _force_c_locale!()
        if !isempty(path)
            open_import_modal!(state, path)
        end
    end

    ds = active_dataset(state)
    if ds !== nothing
        CImGui.SameLine()
        if CImGui.Button("Remove") && length(state.datasets) > 1
            deleteat!(state.datasets, state.active_dataset_idx)
            state.active_dataset_idx = clamp(state.active_dataset_idx, 1, length(state.datasets))
        end

        CImGui.Separator()
        CImGui.Text("Active Curve")
        nchanged, nname = _input_text_string("Name", ds.name)
        nchanged && (ds.name = nname)

        sr_ref = Ref{Cdouble}(ds.strain_rate)
        if CImGui.InputDouble("Strain Rate [1/s]", sr_ref, 0.0, 0.0, "%.4g",
                              CImGui.ImGuiInputTextFlags_EnterReturnsTrue)
            ds.strain_rate = max(1e-12, sr_ref[])
        end

        tt_ref = Ref{Bool}(ds.is_true_stress)
        if CImGui.Checkbox("Data is true stress", tt_ref)
            ds.is_true_stress = tt_ref[]
            ds.dirty_true_stress = true
        end

        CImGui.Text("Accent Color")
        CImGui.SameLine()
        if CImGui.ColorButton("##active_accent", ds.color,
                              CImGui.ImGuiColorEditFlags_NoTooltip | CImGui.ImGuiColorEditFlags_NoDragDrop,
                              CImGui.ImVec2(24, 18))
            CImGui.OpenPopup("active_accent_popup")
        end
        _render_accent_palette_popup!(ds, "active_accent_popup")
    end

    CImGui.Separator()
    if CImGui.CollapsingHeader("Visibility", CImGui.ImGuiTreeNodeFlags_DefaultOpen)
        for (lbl, fld) in _VIEW_TOGGLES
            val_ref = Ref{Bool}(getfield(state, fld))
            if CImGui.Checkbox(lbl, val_ref)
                setfield!(state, fld, val_ref[])
            end
        end
    end
    return nothing
end

function _option_label(options, target, default_label::String)
    idx = findfirst(p -> p[2] == target, options)
    return idx === nothing ? default_label : options[idx][1]
end

function _with_textbox_width(f::Function)
    CImGui.PushItemWidth(CImGui.CalcItemWidth() * 0.60f0)
    try
        f()
    finally
        CImGui.PopItemWidth()
    end
end

function _render_analytical_params!(state::AppState, ds::CurveDataset)
    fit = ds.hardening_fitter
    (fit isa FittedHardeningCurve && fit.func == ds.hardening_interpolant) || return nothing
    specs = hardening_param_specs(fit.func)
    isempty(specs) && return nothing

    CImGui.PushID(ds.id)
    _with_textbox_width() do
        for (idx, spec) in enumerate(specs)
            idx <= length(fit.pmin) || break
            p_ref = Ref{Cdouble}(fit.pmin[idx])
            CImGui.PushID(idx)
            entered = CImGui.InputDouble(spec.label, p_ref, 0.0, 0.0, "%.6g",
                                         CImGui.ImGuiInputTextFlags_EnterReturnsTrue)
            committed = entered || CImGui.IsItemDeactivatedAfterEdit()
            CImGui.PopID()
            if committed && set_hardening_param!(ds, idx, p_ref[])
                validate_state!(state)
            end
        end
    end
    CImGui.PopID()
    return nothing
end

function render_right_panel!(state::AppState)
    ds = active_dataset(state)
    ds === nothing && return nothing

    if CImGui.CollapsingHeader("True Stress & Resampling", CImGui.ImGuiTreeNodeFlags_DefaultOpen)
        curr_lbl = _option_label(RESAMPLE_OPTIONS, ds.resampler, "Linear")
        if CImGui.BeginCombo("Resampler", curr_lbl)
            for (lbl, fn) in RESAMPLE_OPTIONS
                is_sel = (ds.resampler == fn)
                if CImGui.Selectable(lbl, is_sel)
                    ds.resampler = fn
                end
            end
            CImGui.EndCombo()
        end

        if ds.resampler == BSplineApprox
            deg_ref = Ref{Cint}(ds.bspline_degree)
            if CImGui.SliderInt("BSpline Degree", deg_ref, 3, 10)
                ds.bspline_degree = Int(deg_ref[])
                ds.bspline_num_pts = max(ds.bspline_num_pts, ds.bspline_degree + 1)
            end
            npt_ref = Ref{Cint}(ds.bspline_num_pts)
            if CImGui.SliderInt("BSpline Pts", npt_ref, ds.bspline_degree + 1, 100)
                ds.bspline_num_pts = Int(npt_ref[])
            end
        end

        den_ref = Ref{Cint}(ds.resample_density)
        _with_textbox_width() do
            if CImGui.InputInt("Resample N", den_ref)
                ds.resample_density = clamp(Int(den_ref[]), 2, 10_000)
            end
        end

        if CImGui.Button("Resample")
            xr, yr = resample_curve(ds.base_strain, ds.base_stress, ds.resample_density;
                                    resampler = ds.resampler,
                                    d = ds.bspline_degree,
                                    h = ds.bspline_num_pts)
            ds.base_strain = collect(Float64, xr)
            ds.base_stress = collect(Float64, yr)
            ds.dirty_true_stress = true
        end
        CImGui.SameLine()
        if CImGui.Button("Reset Base")
            ds.base_strain = copy(ds.raw_strain)
            ds.base_stress = copy(ds.raw_stress)
            ds.toein = 0.0
            ds.cutoff = isempty(ds.raw_strain) ? 0.0 : last(ds.raw_strain)
            ds.dirty_true_stress = true
        end
    end

    if CImGui.CollapsingHeader("E-Modulus & Offset", CImGui.ImGuiTreeNodeFlags_DefaultOpen)
        fix_ref = Ref{Bool}(ds.is_fixed_modulus)
        if CImGui.Checkbox("Fix Modulus", fix_ref)
            ds.is_fixed_modulus = fix_ref[]
        end
        CImGui.SameLine()
        sync_ref = Ref{Bool}(state.sync_modulus)
        if CImGui.Checkbox("Sync", sync_ref)
            state.sync_modulus = sync_ref[]
            state.sync_modulus && sync_active_modulus!(state)
        end

        e_ref = Ref{Cdouble}(ds.e_modulus)
        _with_textbox_width() do
            if CImGui.InputDouble("E [MPa]", e_ref, 0.0, 0.0, "%.4g",
                                  CImGui.ImGuiInputTextFlags_EnterReturnsTrue)
                if e_ref[] > 0
                    ds.e_modulus = e_ref[]
                    ds.is_fixed_modulus = true
                    ds.dirty_hardening_portion = true
                end
            end
        end

        er_max = isempty(ds.true_strain) ? 0.1f0 : Cfloat(max(last(ds.true_strain) * 0.5, 1e-3))
        er_ref = Ref{Cfloat}(Cfloat(ds.max_elastic_range))
        if CImGui.SliderFloat("Elastic Range", er_ref, 1f-5, er_max, "%.5f")
            ds.max_elastic_range = Float64(er_ref[])
            ds.dirty_modulus = true
        end

        off_ref = Ref{Cfloat}(Cfloat(ds.hardening_offset))
        if CImGui.SliderFloat("Plastic Offset", off_ref, 0.0f0, 0.05f0, "%.5f")
            ds.hardening_offset = Float64(off_ref[])
            ds.dirty_hardening_portion = true
        end
    end

    if CImGui.CollapsingHeader("Hardening Fit", CImGui.ImGuiTreeNodeFlags_DefaultOpen)
        fit_lbl = _option_label(FIT_OPTIONS, ds.hardening_interpolant, "Swift")
        if CImGui.BeginCombo("Method", fit_lbl)
            for (lbl, fn) in FIT_OPTIONS
                if CImGui.Selectable(lbl, ds.hardening_interpolant == fn)
                    ds.hardening_interpolant = fn
                    ds.dirty_fit = true
                end
            end
            CImGui.EndCombo()
        end

        if ds.hardening_interpolant in SPLINE_HARDENING_LAWS || ds.hardening_interpolant == ISpline
            sp_ref = Ref{Cint}(ds.spline_num_pts)
            if CImGui.SliderInt("Spline Points", sp_ref, 3, 25)
                ds.spline_num_pts = Int(sp_ref[])
                ds.dirty_fit = true
            end
        elseif ds.hardening_interpolant in PARAMETRIC_HARDENING_LAWS
            _render_analytical_params!(state, ds)
        end

        CImGui.Separator()
        mps_ref = Ref{Cdouble}(ds.max_plastic_strain)
        _with_textbox_width() do
            if CImGui.InputDouble("Extrapolate To", mps_ref, 0.0, 0.0, "%.4g",
                                  CImGui.ImGuiInputTextFlags_EnterReturnsTrue) ||
               CImGui.IsItemDeactivatedAfterEdit()
                min_ep = isempty(ds.hard_strain) ? 0.0 : last(ds.hard_strain)
                ds.max_plastic_strain = max(min_ep, mps_ref[])
            end
        end

        jf_ref = Ref{Bool}(state.joint_fit_mode)
        if CImGui.Checkbox("Joint Multi-Rate Fit", jf_ref)
            state.joint_fit_mode = jf_ref[]
            for d in state.datasets
                d.dirty_fit = true
            end
        end

        em_ref = Ref{Bool}(state.enforce_monotonicity)
        if CImGui.Checkbox("Enforce Monotonicity", em_ref)
            state.enforce_monotonicity = em_ref[]
            for d in state.datasets
                d.dirty_fit = true
            end
        end

        nc_ref = Ref{Bool}(state.enforce_non_crossing)
        if CImGui.Checkbox("Enforce Non-Crossing", nc_ref)
            state.enforce_non_crossing = nc_ref[]
            for d in state.datasets
                d.dirty_fit = true
            end
        end

        CImGui.Text("Smoothness Penalty")
        ip_ref = Ref{Cfloat}(Cfloat(state.inflection_penalty))
        if CImGui.SliderFloat("##SmoothnessPenalty", ip_ref, 0.0f0, 10.0f0, "%.2f")
            state.inflection_penalty = Float64(ip_ref[])
            for d in state.datasets
                d.dirty_fit = true
            end
        end
    end

    if CImGui.CollapsingHeader("Export")
        ed_ref = Ref{Cint}(state.export_density)
        _with_textbox_width() do
            if CImGui.InputInt("Points", ed_ref)
                state.export_density = clamp(Int(ed_ref[]), 2, 10_000)
            end
        end

        if CImGui.Button("Export to")
            state.export_card_modal = ExportCardModalState(; title = state.material_name)
        end
        if !isempty(_EXPORT_STATUS[])
            CImGui.TextWrapped(_EXPORT_STATUS[])
        end
    end
    return nothing
end

function _combo_string(label::String, current::String, options::AbstractVector{String})
    selected = current
    if CImGui.BeginCombo(label, current)
        for opt in options
            if CImGui.Selectable(opt, opt == current)
                selected = opt
            end
        end
        CImGui.EndCombo()
    end
    return selected
end

function _render_solver_model_options!(card::ExportCardModalState,
                                      ::Union{Val{Symbol("LS-DYNA")}, Val{Symbol("Radioss / OpenCourant")}, Val{Symbol("PAM-CRASH")}},
                                      ::Union{Val{:MAT_024}, Val{:MAT_089}, Val{:LAW36}, Val{:MAT103}},
                                      n_visible::Int)
    _render_common_card_fields!(card, n_visible; show_ids = true, show_vp = true, show_true_stress = false)
end

function _render_solver_model_options!(card::ExportCardModalState,
                                      ::Val{Symbol("ANSYS APDL")},
                                      ::Val{:MISO},
                                      n_visible::Int)
    _render_common_card_fields!(card, n_visible; show_ids = false, show_vp = false, show_true_stress = true)
end

function _render_solver_model_options!(card::ExportCardModalState,
                                      ::Val{Symbol("ANSYS Engineering Data")},
                                      ::Val{:XML},
                                      n_visible::Int)
    _render_common_card_fields!(card, n_visible; show_ids = false, show_vp = false,
                                show_true_stress = false, show_log_sr = false,
                                show_mid = false, ansys_units = true)
end

function _render_solver_model_options!(card::ExportCardModalState,
                                      ::Val{Symbol("Abaqus")},
                                      ::Val{:PLASTIC},
                                      n_visible::Int)
    _render_common_card_fields!(card, n_visible; show_ids = false, show_vp = false, show_true_stress = false)
end

function _render_solver_model_options!(card::ExportCardModalState,
                                      ::Val{Symbol("Nastran / OptiStruct")},
                                      ::Val{:MATS1},
                                      n_visible::Int)
    _render_common_card_fields!(card, n_visible; show_ids = true, show_vp = false, show_true_stress = false, show_log_sr = false)
end

function _render_solver_model_options!(card::ExportCardModalState,
                                      ::Val{:None},
                                      ::Val,
                                      n_visible::Int)
    cx_ref = Ref{Bool}(card.common_x_axis)
    if CImGui.Checkbox("Export in 1 file (common X axis)", cx_ref)
        card.common_x_axis = cx_ref[]
    end
    eh_ref = Ref{Bool}(card.export_hardening)
    if CImGui.Checkbox("Export Fitted Hardening Curves", eh_ref)
        card.export_hardening = eh_ref[]
    end
    et_ref = Ref{Bool}(card.export_true_stress_fit)
    if CImGui.Checkbox("Export Fitted Stress-Strain Curves", et_ref)
        card.export_true_stress_fit = et_ref[]
    end
    return nothing
end

function _render_common_card_fields!(card::ExportCardModalState, n_visible::Int;
                                     show_ids::Bool, show_vp::Bool, show_true_stress::Bool,
                                     show_log_sr::Bool = true, show_mid::Bool = true,
                                     ansys_units::Bool = false)
    t_changed, new_title = _input_text_string("Material Title", card.title)
    t_changed && (card.title = new_title)

    ro_ref = Ref{Cdouble}(card.density)
    if CImGui.InputDouble("Density [g/cm^3]", ro_ref, 0.0, 0.0, "%.4g")
        card.density = max(0.0, ro_ref[])
    end
    if ansys_units
        CImGui.TextDisabled("Export density: $(round(card.density * 1000.0; sigdigits = 6)) kg/m^3")
    else
        scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
        CImGui.TextDisabled("Export density: $(round(card.density * 1e-9 * scales.density; sigdigits = 4)) $(card.mass_unit)/$(card.length_unit)^3")
    end

    pr_ref = Ref{Cdouble}(card.poisson)
    if CImGui.InputDouble("Poisson Ratio", pr_ref, 0.0, 0.0, "%.4g")
        card.poisson = clamp(pr_ref[], 0.0, 0.499)
    end

    mid_ref = Ref{Cint}(card.mid)
    if show_mid && CImGui.InputInt("MID", mid_ref)
        card.mid = max(1, Int(mid_ref[]))
    end

    cid_ref = Ref{Cint}(card.cid_offset)
    if show_ids && CImGui.InputInt("CID / Table Offset", cid_ref)
        card.cid_offset = max(1, Int(cid_ref[]))
    end

    if show_vp
        vp_ref = Ref{Bool}(card.viscoplastic)
        if CImGui.Checkbox("Viscoplastic Formulation (VP = 1)", vp_ref)
            card.viscoplastic = vp_ref[]
        end
    end

    if show_true_stress
        uts_ref = Ref{Bool}(card.use_true_stress)
        if CImGui.Checkbox("Use True Stress Curves", uts_ref)
            card.use_true_stress = uts_ref[]
        end
    end

    if show_log_sr && n_visible > 1
        lsr_ref = Ref{Bool}(card.log_strain_rate)
        if CImGui.Checkbox("Log Strain Rates in Table (ln)", lsr_ref)
            card.log_strain_rate = lsr_ref[]
        end
    end
    return nothing
end

function render_export_card_modal!(state::AppState)
    card = state.export_card_modal
    card === nothing && return nothing

    CImGui.OpenPopup("Export Material Card")
    flags = CImGui.ImGuiWindowFlags_AlwaysAutoResize
    if CImGui.BeginPopupModal("Export Material Card", C_NULL, flags)
        solvers = sort!(collect(keys(SOLVER_MODELS)))
        new_solver = _combo_string("Solver", card.solver, solvers)
        if new_solver != card.solver
            card.solver = new_solver
            models = SOLVER_MODELS[card.solver]
            if !(card.model in models)
                card.model = first(models)
            end
        end

        models = SOLVER_MODELS[card.solver]
        card.model = _combo_string("Material Model", card.model, models)

        CImGui.Separator()
        if card.solver == "ANSYS Engineering Data"
            CImGui.Text("Export Units: mm, sec, MPa, density in kg/m^3")
        else
            CImGui.Text("Export Units (scaled from mm, s, tonne, MPa, N)")
            card.length_unit = _combo_string("Length Unit", card.length_unit, ["mm", "m", "cm", "in"])
            card.time_unit   = _combo_string("Time Unit", card.time_unit, ["s", "ms"])
            card.mass_unit   = _combo_string("Mass Unit", card.mass_unit, ["tonne", "kg", "g"])
        end

        CImGui.Separator()
        valid_curves = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                              state.datasets)
        n_visible = length(valid_curves)
        CImGui.Text("Active (visible) fitted curves to export: $n_visible")
        if n_visible == 1
            desc = card.solver == "LS-DYNA" ? "Single curve -> *DEFINE_CURVE (LCID = $(card.cid_offset))" :
                   card.solver == "ANSYS APDL" ? "Single curve -> TB,MISO (MAT = $(card.mid))" :
                   card.solver == "ANSYS Engineering Data" ? "Single curve -> Engineering Data XML (Isotropic Elasticity + MISO)" :
                   card.solver == "PAM-CRASH" ? "Single curve -> FUNCT / $(card.cid_offset)" :
                   card.solver == "Abaqus" ? "Single curve -> *PLASTIC" :
                   card.solver == "Nastran / OptiStruct" ? "MAT1 + MATS1 + TABLES1 (TID = $(card.cid_offset))" :
                   card.solver == "None" ? "Single curve -> <name>_hardening / <name>_true_stress" :
                                                 "Single curve -> /FUNCT/$(card.cid_offset)"
            CImGui.TextDisabled(desc)
        elseif n_visible > 1
            desc = card.solver == "LS-DYNA" ? "Multiple curves -> *DEFINE_TABLE_2D (TBID = $(card.cid_offset), LCIDs = $(card.cid_offset + 1)..$(card.cid_offset + n_visible))" :
                   card.solver == "ANSYS APDL" ? "Multiple curves -> TB,MISO + TB,RATE (MAT = $(card.mid))" :
                   card.solver == "ANSYS Engineering Data" ? "Selected curve -> Engineering Data XML (Isotropic Elasticity + MISO)" :
                   card.solver == "PAM-CRASH" ? "Multiple curves -> MATER / $(card.mid) / 103 (FUNCT / $(card.cid_offset)..$(card.cid_offset + n_visible - 1))" :
                   card.solver == "Abaqus" ? "Multiple curves -> *PLASTIC + *RATE DEPENDENT" :
                   card.solver == "Nastran / OptiStruct" ? "Lowest strain-rate curve -> MAT1 + MATS1 + TABLES1 (TID = $(card.cid_offset))" :
                   card.solver == "None" ? (card.common_x_axis ? "Common X file(s): <name>_hardening / <name>_true_stress" :
                                                                 "Separate files per curve in chosen folder") :
                                                 "Multiple curves -> /MAT/LAW36 (/FUNCT/$(card.cid_offset)../FUNCT/$(card.cid_offset + n_visible - 1))"
            CImGui.TextDisabled(desc)
        end

        if card.solver == "ANSYS Engineering Data" && n_visible > 1
            selected_ds = _resolve_single_curve(state, valid_curves, card)
            card.selected_curve_id = selected_ds.id
            curve_label(d) = "$(d.name) ($(round(d.strain_rate; sigdigits = 3))/s)"
            if CImGui.BeginCombo("Curve to Export", curve_label(selected_ds))
                for d in valid_curves
                    CImGui.PushID(d.id)
                    if CImGui.Selectable(curve_label(d), d.id == card.selected_curve_id)
                        card.selected_curve_id = d.id
                    end
                    CImGui.PopID()
                end
                CImGui.EndCombo()
            end
        end

        CImGui.Separator()
        _render_solver_model_options!(card, Val(Symbol(card.solver)), Val(Symbol(card.model)), n_visible)

        CImGui.Separator()
        if CImGui.Button("Export")
            try
                ext = solver_file_filter(card.solver, card.model)
                if card.solver == "None" && n_visible > 1 && !card.common_x_axis
                    picked_dir = NativeFileDialog.pick_folder(state.export_folder)
                    _force_c_locale!()
                    if !isempty(picked_dir)
                        outpath = export_material_card(state, card; folder = picked_dir)
                        state.export_folder = picked_dir
                        _EXPORT_STATUS[] = "Exported text curves to $(picked_dir)"
                        state.export_card_modal = nothing
                        CImGui.CloseCurrentPopup()
                    end
                else
                    safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
                    default_path = joinpath(state.export_folder, "$(safe_title)_$(lowercase(replace(card.model, ' ' => '_'))).$(ext)")
                    picked = NativeFileDialog.save_file(default_path; filterlist = ext)
                    _force_c_locale!()
                    if !isempty(picked)
                        if isempty(splitext(picked)[2])
                            picked = "$(picked).$(ext)"
                        end
                        outpath = export_material_card(state, card; outpath = picked)
                        state.export_folder = dirname(outpath)
                        _EXPORT_STATUS[] = "Saved: $(basename(outpath))"
                        state.export_card_modal = nothing
                        CImGui.CloseCurrentPopup()
                    end
                end
            catch e
                _EXPORT_STATUS[] = "Export failed: $e"
            end
        end
        CImGui.SameLine()
        if CImGui.Button("Cancel")
            state.export_card_modal = nothing
            CImGui.CloseCurrentPopup()
        end

        CImGui.EndPopup()
    end
    return nothing
end
