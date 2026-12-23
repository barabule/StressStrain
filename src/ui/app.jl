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

"""
    render_plot!(state::AppState)

Render the 2D stress-strain and hardening curves using ImPlot.
"""
function render_plot!(state::AppState)
    ImPlot.SetNextAxisLimitsX(0.0, 0.15, ImPlot.ImPlotCond_Once)
    ImPlot.SetNextAxisLimitsY(0.0, 150.0, ImPlot.ImPlotCond_Once)

    plot_size = CImGui.ImVec2(-1, -30)
    if ImPlot.BeginPlot(state.material_name, "True Strain [-]", "True Stress [MPa]", plot_size)
        for ds in state.datasets
            ds.visible || continue

            if state.show_raw && !isempty(ds.raw_strain)
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(0.6f0, 0.6f0, 0.6f0, 0.6f0),
                    LineWeight = 1.0f0,
                )
                ImPlot.PlotLine("$(ds.name) (Raw)", ds.raw_strain, ds.raw_stress; spec)
            end

            if state.show_true_stress && !isempty(ds.true_strain)
                c = ds.color
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(c[1], c[2], c[3], 0.85f0),
                    LineWeight = 1.5f0,
                )
                ImPlot.PlotLine("$(ds.name) (True)", ds.true_strain, ds.true_stress; spec)
            end

            if state.show_hardening_points && !isempty(ds.hard_strain)
                spec = ImPlot.ImPlotSpec(;
                    Marker = ImPlot.ImPlotMarker_Circle,
                    MarkerSize = 4.0f0,
                    MarkerFillColor = CImGui.ImVec4(0.85f0, 0.2f0, 0.2f0, 0.9f0),
                    LineColor = CImGui.ImVec4(0.85f0, 0.2f0, 0.2f0, 0.9f0),
                )
                ImPlot.PlotScatter("$(ds.name) (Hardening Pts)", ds.hard_strain, ds.hard_stress; spec)
            end

            if state.show_hardening_fit && ds.hardening_fitter !== nothing && ds.max_plastic_strain > 0
                epi = collect(LinRange(0.0, ds.max_plastic_strain, state.plot_density))
                ssi = collect(Float64, ds.hardening_fitter.(epi))
                spec = ImPlot.ImPlotSpec(;
                    LineColor = CImGui.ImVec4(0.05f0, 0.05f0, 0.05f0, 1.0f0),
                    LineWeight = 2.5f0,
                )
                ImPlot.PlotLine("$(ds.name) (Fit)", epi, ssi; spec)
            end
        end
        ImPlot.EndPlot()
    end
    return nothing
end

"""
    render_frame!(state::AppState)

Run incremental recomputation and draw one frame of the main CImGui window.
"""
function render_frame!(state::AppState)
    update_dirty!(state)

    viewport = CImGui.GetMainViewport()
    CImGui.SetNextWindowPos(viewport.WorkPos)
    CImGui.SetNextWindowSize(viewport.WorkSize)

    flags = CImGui.ImGuiWindowFlags_NoDecoration |
            CImGui.ImGuiWindowFlags_NoMove |
            CImGui.ImGuiWindowFlags_NoSavedSettings

    if CImGui.Begin("StressStrain Main", C_NULL, flags)
        CImGui.Text("StressStrain Fitter (Drop a CSV/TXT file to import)")
        if !isempty(state.dropped_files)
            CImGui.SameLine()
            CImGui.TextColored(CImGui.ImVec4(0.2f0, 0.7f0, 0.2f0, 1.0f0),
                                "| Queued drops: $(length(state.dropped_files))")
        end

        render_plot!(state)

        ds = active_dataset(state)
        status = isnothing(ds) ? "No dataset loaded" : ds.fit_status_text
        CImGui.Text(status)
    end
    CImGui.End()
    return nothing
end

"""
    launch_gui(data = nothing; window_size = (1280, 800), window_title = "StressStrain Fitter", precompile_run = false)

Launch the interactive CImGui + ImPlot StressStrain GUI.
When `precompile_run = true`, runs state initialization headlessly without opening a window.
"""
function launch_gui(data = nothing;
                    window_size::Tuple{Int, Int} = (1280, 800),
                    window_title::String = "StressStrain Fitter",
                    precompile_run::Bool = false)
    state = make_initial_state(data)
    precompile_run && return state

    CImGui.set_backend(:GlfwOpenGL3)
    ctx = CImGui.CreateContext()
    p_ctx = ImPlot.CreateContext()

    drop_registered = Ref(false)

    CImGui.render(ctx;
                  window_size = window_size,
                  window_title = window_title,
                  on_exit = () -> ImPlot.DestroyContext(p_ctx)) do
        if !drop_registered[]
            win = CImGui.current_window()
            if win !== nothing
                GLFW.SetDropCallback(win, (_, paths) -> append!(state.dropped_files, paths))
                drop_registered[] = true
            end
        end
        render_frame!(state)
    end

    return state
end
