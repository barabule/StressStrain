"""
    make_initial_state(data = nothing) -> AppState

Construct an `AppState` populated with either `data` (a NamedTuple/struct with
`:strain` and `:stress` fields) or a default synthetic stress-strain curve.
"""
function make_initial_state(data = nothing)
    if isnothing(data)
        strain = collect(LinRange(0.0, 0.1, 100))
        stress = @. 100.0 * strain^0.16 + rand() * 2.0
        data = (; strain, stress)
    end

    ds = CurveDataset(;
        id = 1,
        name = "Curve 1",
        raw_strain = collect(Float64, data.strain),
        raw_stress = collect(Float64, data.stress),
    )
    export_folder = haskey(data, :folder) ? String(data.folder) : pwd()
    state = AppState(;
        datasets = [ds],
        export_folder = export_folder,
    )
    update_dirty!(state)
    return state
end

function _plot_dashed_line!(label::String, x0::Real, y0::Real, x1::Real, y1::Real;
                            LineColor::CImGui.ImVec4,
                            LineWeight::Float32 = 1.0f0,
                            dash_px::Float32 = 8.0f0,
                            gap_px::Float32 = 5.0f0,
                            extra_flags::Cint = Cint(0))
    p0 = ImPlot.PlotToPixels(Float64(x0), Float64(y0))
    p1 = ImPlot.PlotToPixels(Float64(x1), Float64(y1))
    px_len = hypot(p1.x - p0.x, p1.y - p0.y)
    step_px = dash_px + gap_px
    n_dashes = px_len > 1.0 ? clamp(floor(Int, px_len / step_px), 1, 200) : 1

    xs = Vector{Float64}(undef, 2 * n_dashes)
    ys = Vector{Float64}(undef, 2 * n_dashes)
    dx = Float64(x1 - x0)
    dy = Float64(y1 - y0)
    for k in 0:(n_dashes - 1)
        t0 = px_len > 1.0 ? (k * step_px / px_len) : 0.0
        t1 = px_len > 1.0 ? min(1.0, (k * step_px + dash_px) / px_len) : 1.0
        idx = 2 * k + 1
        xs[idx] = Float64(x0) + t0 * dx
        ys[idx] = Float64(y0) + t0 * dy
        xs[idx + 1] = Float64(x0) + t1 * dx
        ys[idx + 1] = Float64(y0) + t1 * dy
    end

    flags = Cint(ImPlot.ImPlotLineFlags_Segments) | extra_flags
    spec = ImPlot.ImPlotSpec(;
        LineColor = LineColor,
        LineWeight = LineWeight,
        Flags = flags,
    )
    ImPlot.PlotLine(label, xs, ys; spec = spec)
    return nothing
end

function reconstructed_true_stress_curve(ds::CurveDataset, n::Int)
    ep = collect(LinRange(0.0, ds.max_plastic_strain, n))
    sf = collect(Float64, ds.hardening_fitter.(ep))
    et = ep .+ sf ./ ds.e_modulus
    pushfirst!(et, 0.0)
    pushfirst!(sf, 0.0)
    return (et, sf)
end

"""
    render_plot!(state::AppState)

Render the 2D stress-strain and hardening curves, interactive drag lines,
and inline Bézier editor using ImPlot.
"""
function render_plot!(state::AppState)
    ImPlot.SetNextAxisLimitsX(0.0, 0.15, ImPlot.ImPlotCond_Once)
    ImPlot.SetNextAxisLimitsY(0.0, 150.0, ImPlot.ImPlotCond_Once)

    ImPlot.PushStyleColor(ImPlot.ImPlotCol_PlotBg, CImGui.ImVec4(0.96f0, 0.96f0, 0.97f0, 1.0f0))
    ImPlot.PushStyleColor(ImPlot.ImPlotCol_FrameBg, CImGui.ImVec4(0.92f0, 0.92f0, 0.94f0, 1.0f0))

    plot_size = CImGui.ImVec2(-1, -1)
    if ImPlot.BeginPlot(state.material_name, "True Strain [-]", "True Stress [MPa]", plot_size)
        ImPlot.SetupLegend(ImPlot.ImPlotLocation_SouthEast)
        active_ds = active_dataset(state)

        for ds in state.datasets
            ds.visible || continue

            c = ds.color

            if state.show_raw && !isempty(ds.raw_strain)
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.35f0),
                    LineWeight = 1.0f0,
                )
                ImPlot.PlotLine("$(ds.name) (Raw)", ds.raw_strain, ds.raw_stress; spec)
            end

            if state.show_engineering && !ds.is_true_stress && !isempty(ds.base_strain)
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.55f0),
                    LineWeight = 1.0f0,
                )
                ImPlot.PlotLine("$(ds.name) (Eng)", ds.base_strain, ds.base_stress; spec)
            end

            if state.show_true_stress && !isempty(ds.true_strain)
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.9f0),
                    LineWeight = 1.0f0,
                )
                ImPlot.PlotLine("$(ds.name) (True)", ds.true_strain, ds.true_stress; spec)
            end

            if state.show_hardening_points && !isempty(ds.hard_strain)
                spec = ImPlot.ImPlotSpec(;
                    Marker = ImPlot.ImPlotMarker_Cross,
                    MarkerSize = 3.0f0,
                    MarkerLineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.9f0),
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.9f0),
                    LineWeight = 1.0f0,
                )
                ImPlot.PlotScatter("$(ds.name) (Hardening Pts)", ds.hard_strain, ds.hard_stress; spec)
            end

            if state.show_hardening_fit && ds.hardening_fitter !== nothing && ds.max_plastic_strain > 0
                epi = collect(LinRange(0.0, ds.max_plastic_strain, state.plot_density))
                ssi = collect(Float64, ds.hardening_fitter.(epi))
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 1.0f0),
                    LineWeight = 2.0f0,
                )
                ImPlot.PlotLine("$(ds.name) (Fit)", epi, ssi; spec)
            end

            if state.show_true_stress_fit && ds.hardening_fitter !== nothing && ds.e_modulus > 0 && ds.max_plastic_strain > 0
                et, sf = reconstructed_true_stress_curve(ds, state.plot_density)
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.9f0),
                    LineWeight = 2.0f0,
                )
                ImPlot.PlotLine("$(ds.name) (True Fit)", et, sf; spec)
            end
        end

        # Active dataset overlays: modulus line, offset line, interactive DragLineX, Bézier
        if active_ds !== nothing && active_ds.visible
            ac = active_ds.color
            if state.show_modulus_line && active_ds.e_modulus > 0 && !isempty(active_ds.true_stress)
                E = active_ds.e_modulus
                smax = maximum(active_ds.true_stress)
                tmax = min(last(active_ds.true_strain), smax / E)
                _plot_dashed_line!("E Modulus", 0.0, 0.0, tmax, E * tmax;
                                   LineColor = CImGui.ImVec4(ac[1], ac[2], ac[3], 0.85f0),
                                   LineWeight = 1.5f0)

                if state.show_offset_line
                    off = active_ds.hardening_offset
                    _plot_dashed_line!("Offset", off, 0.0, tmax + off, E * tmax;
                                       LineColor = CImGui.ImVec4(ac[1], ac[2], ac[3], 0.45f0),
                                       LineWeight = 1.0f0)
                end
            end

            if (state.show_drag_lines || state.show_toein) && length(active_ds.base_strain) >= 2
                max_base = last(active_ds.base_strain)
                min_gap = max(1e-4, 0.01 * max_base)
                lims = ImPlot.GetPlotLimits()
                nofit = Cint(ImPlot.ImPlotItemFlags_NoFit)

                if state.show_toein
                    toe_ref = Ref{Cdouble}(active_ds.toein)
                    if ImPlot.DragLineX(1, toe_ref, CImGui.ImVec4(0.1f0, 0.1f0, 0.1f0, 0.0f0), 1.5f0)
                        active_ds.toein = clamp(toe_ref[], 0.0, max(0.0, active_ds.cutoff - min_gap))
                        active_ds.dirty_true_stress = true
                    end
                    _plot_dashed_line!("##drag_toe", active_ds.toein, lims.Y.Min, active_ds.toein, lims.Y.Max;
                                       LineColor = CImGui.ImVec4(0.1f0, 0.1f0, 0.1f0, 0.85f0),
                                       LineWeight = 1.5f0,
                                       extra_flags = nofit)
                end

                if state.show_drag_lines
                    el_ref = Ref{Cdouble}(active_ds.max_elastic_range)
                    if ImPlot.DragLineX(2, el_ref, CImGui.ImVec4(0.15f0, 0.7f0, 0.2f0, 0.0f0), 1.5f0)
                        active_ds.max_elastic_range = clamp(el_ref[], 1e-5, max(1e-5, active_ds.cutoff))
                        active_ds.dirty_modulus = true
                    end
                    _plot_dashed_line!("##drag_el", active_ds.max_elastic_range, lims.Y.Min, active_ds.max_elastic_range, lims.Y.Max;
                                       LineColor = CImGui.ImVec4(0.15f0, 0.7f0, 0.2f0, 0.85f0),
                                       LineWeight = 1.5f0,
                                       extra_flags = nofit)

                    cut_ref = Ref{Cdouble}(active_ds.cutoff)
                    if ImPlot.DragLineX(3, cut_ref, CImGui.ImVec4(0.85f0, 0.15f0, 0.15f0, 0.0f0), 1.5f0)
                        active_ds.cutoff = clamp(cut_ref[], active_ds.toein + min_gap, max_base * 1.1)
                        active_ds.dirty_true_stress = true
                    end
                    _plot_dashed_line!("##drag_cut", active_ds.cutoff, lims.Y.Min, active_ds.cutoff, lims.Y.Max;
                                       LineColor = CImGui.ImVec4(0.85f0, 0.15f0, 0.15f0, 0.85f0),
                                       LineWeight = 1.5f0,
                                       extra_flags = nofit)
                end

                y_span = lims.Y.Max - lims.Y.Min
                y_toe = lims.Y.Min + 0.94 * y_span
                y_el  = lims.Y.Min + 0.87 * y_span
                y_cut = lims.Y.Min + 0.92 * y_span

                if state.show_toein
                    ImPlot.PlotText("Toe-in", active_ds.toein, y_toe, CImGui.ImVec2(28, 0),
                                    ImPlot.ImPlotSpec(; LineColor = CImGui.ImVec4(0.1f0, 0.1f0, 0.1f0, 0.9f0)))
                end
                if state.show_drag_lines
                    ImPlot.PlotText("Elastic range end", active_ds.max_elastic_range, y_el, CImGui.ImVec2(62, 0),
                                    ImPlot.ImPlotSpec(; LineColor = CImGui.ImVec4(0.12f0, 0.65f0, 0.18f0, 0.95f0)))
                    ImPlot.PlotText("Cutoff strain", active_ds.cutoff, y_cut, CImGui.ImVec2(-52, 0),
                                    ImPlot.ImPlotSpec(; LineColor = CImGui.ImVec4(0.8f0, 0.15f0, 0.25f0, 0.95f0)))
                end
            end

            if state.bezier_edit_active
                render_bezier_overlay!(state, active_ds)
            end
        end

        ImPlot.EndPlot()
    end
    ImPlot.PopStyleColor(2)
    return nothing
end

"""
    render_frame!(state::AppState)

Run incremental recomputation and draw one frame of the main CImGui window.
"""
function render_frame!(state::AppState)
    update_dirty!(state)
    render_menu_bar!(state)

    viewport = unsafe_load(CImGui.GetMainViewport())
    CImGui.SetNextWindowPos(viewport.WorkPos)
    CImGui.SetNextWindowSize(viewport.WorkSize)

    flags = CImGui.ImGuiWindowFlags_NoDecoration |
            CImGui.ImGuiWindowFlags_NoMove |
            CImGui.ImGuiWindowFlags_NoSavedSettings |
            CImGui.ImGuiWindowFlags_NoBringToFrontOnFocus

    if CImGui.Begin("StressStrain Main", C_NULL, flags)
        if CImGui.BeginChild("LeftPanel", CImGui.ImVec2(250, -30), CImGui.ImGuiChildFlags_Borders)
            render_left_panel!(state)
        end
        CImGui.EndChild()

        CImGui.SameLine()
        if CImGui.BeginChild("CenterPlot", CImGui.ImVec2(-320, -30), CImGui.ImGuiChildFlags_None)
            render_plot!(state)
        end
        CImGui.EndChild()

        CImGui.SameLine()
        if CImGui.BeginChild("RightPanel", CImGui.ImVec2(0, -30), CImGui.ImGuiChildFlags_Borders)
            render_right_panel!(state)
        end
        CImGui.EndChild()

        ds = active_dataset(state)
        status = isnothing(ds) ? "No dataset loaded" : ds.fit_status_text
        CImGui.Text(status)
        if !isempty(state.global_status_text)
            CImGui.SameLine()
            all_ok = state.rate_ordering_ok && all(d -> d.is_monotonic, state.datasets)
            col = all_ok ? CImGui.ImVec4(0.2f0, 0.75f0, 0.25f0, 1.0f0) :
                           CImGui.ImVec4(0.95f0, 0.35f0, 0.2f0, 1.0f0)
            CImGui.TextColored(col, " | " * state.global_status_text)
        end
    end
    CImGui.End()

    render_import_modal!(state)
    render_export_card_modal!(state)
    return nothing
end

"""
    launch_gui(data = nothing; window_size = (1280, 800), window_title = "StressStrain Fitter", precompile_run = false)

Launch the interactive CImGui + ImPlot StressStrain GUI.
When `precompile_run = true`, runs state initialization headlessly without opening a window.
"""
function _force_c_locale!()
    @static if Sys.islinux() || Sys.isapple()
        ccall(:setlocale, Ptr{Cchar}, (Cint, Cstring), 1, "C")
    end
    return nothing
end

function _load_ui_font!()
    candidates = (
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        "C:\\Windows\\Fonts\\segoeui.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    )
    for path in candidates
        if isfile(path)
            io = unsafe_load(CImGui.GetIO())
            CImGui.AddFontFromFileTTF(io.Fonts, path, 15.0f0)
            return true
        end
    end
    return false
end

function launch_gui(data = nothing;
                    window_size::Tuple{Int, Int} = (1400, 860),
                    window_title::String = "StressStrain Fitter",
                    precompile_run::Bool = false)
    state = make_initial_state(data)
    precompile_run && return state

    CImGui.set_backend(:GlfwOpenGL3)
    ctx = CImGui.CreateContext()
    p_ctx = ImPlot.CreateContext()
    ImPlot.StyleColorsLight(ImPlot.GetStyle())
    _load_ui_font!()

    drop_registered = Ref(false)

    CImGui.render(ctx;
                  window_size = window_size,
                  window_title = window_title,
                  on_exit = () -> ImPlot.DestroyContext(p_ctx)) do
        if !drop_registered[]
            _force_c_locale!()
            win = CImGui.current_window()
            if win !== nothing
                GLFW.SetDropCallback(win, (_, paths) -> append!(state.dropped_files, paths))
                drop_registered[] = true
            end
        end
        render_frame!(state)
    end

    return nothing
end
