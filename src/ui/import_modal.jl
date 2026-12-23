const CURVE_PALETTE = NTuple{4, Float32}[
    (0.12f0, 0.47f0, 0.71f0, 1.0f0),
    (0.84f0, 0.15f0, 0.16f0, 1.0f0),
    (0.17f0, 0.63f0, 0.17f0, 1.0f0),
    (0.58f0, 0.40f0, 0.74f0, 1.0f0),
    (1.00f0, 0.50f0, 0.05f0, 1.0f0),
    (0.55f0, 0.34f0, 0.29f0, 1.0f0),
]

"""
    open_import_modal!(state::AppState, filepath::AbstractString) -> Bool

Parse `filepath` into a `DataFrame` and open the import modal in `state`.
Returns `true` on success, `false` if the file cannot be parsed or has `< 2` columns.
"""
function open_import_modal!(state::AppState, filepath::AbstractString)
    isfile(filepath) || return false
    df = try
        CSV.read(filepath, DataFrame)
    catch
        return false
    end
    size(df, 2) >= 2 || return false

    state.import_modal = ImportModalState(;
        filepath = String(filepath),
        df = df,
    )
    return true
end

function update_import_preview!(im::ImportModalState)
    im.strain = Float64.(im.df[:, im.strain_col]) .* im.strain_mult
    im.stress = Float64.(im.df[:, im.stress_col]) .* im.stress_mult
    im.abnormal_indices = find_abnormal_points((; strain = im.strain, stress = im.stress))
    return nothing
end

function clean_import_data!(im::ImportModalState; maxiter::Int = 10)
    for _ in 1:maxiter
        isempty(im.abnormal_indices) && break
        deleteat!(im.strain, im.abnormal_indices)
        deleteat!(im.stress, im.abnormal_indices)
        im.abnormal_indices = find_abnormal_points((; strain = im.strain, stress = im.stress))
    end
    return nothing
end

"""
    commit_import!(state::AppState, im::ImportModalState) -> CurveDataset

Create a `CurveDataset` from `im`, append it to `state.datasets`, select it,
and close the import modal.
"""
function commit_import!(state::AppState, im::ImportModalState)
    next_id = isempty(state.datasets) ? 1 : maximum(d -> d.id, state.datasets) + 1
    color = CURVE_PALETTE[mod1(next_id, length(CURVE_PALETTE))]
    name = splitext(basename(im.filepath))[1]

    ds = CurveDataset(;
        id = next_id,
        name = name,
        strain_rate = im.strain_rate,
        color = color,
        is_true_stress = im.is_true_stress,
        raw_strain = copy(im.strain),
        raw_stress = copy(im.stress),
    )
    push!(state.datasets, ds)
    state.active_dataset_idx = length(state.datasets)
    state.export_folder = dirname(im.filepath)
    state.import_modal = nothing
    return ds
end

"""
    render_import_modal!(state::AppState)

Process queued dropped files and render the CImGui import modal popup when active.
"""
function render_import_modal!(state::AppState)
    if state.import_modal === nothing && !isempty(state.dropped_files)
        path = popfirst!(state.dropped_files)
        open_import_modal!(state, path)
    end

    im = state.import_modal
    im === nothing && return nothing

    CImGui.OpenPopup("Import Data")
    flags = CImGui.ImGuiWindowFlags_AlwaysAutoResize
    if CImGui.BeginPopupModal("Import Data", C_NULL, flags)
        CImGui.Text("File: $(basename(im.filepath)) ($(im.num_cols) columns)")
        CImGui.Separator()

        sc_ref = Ref{Cint}(im.strain_col)
        yc_ref = Ref{Cint}(im.stress_col)
        changed = false
        if CImGui.SliderInt("Strain Column", sc_ref, 1, im.num_cols)
            im.strain_col = Int(sc_ref[])
            if im.strain_col == im.stress_col && im.num_cols > 1
                im.stress_col = first(filter(!=(im.strain_col), 1:im.num_cols))
            end
            changed = true
        end
        if CImGui.SliderInt("Stress Column", yc_ref, 1, im.num_cols)
            im.stress_col = Int(yc_ref[])
            if im.stress_col == im.strain_col && im.num_cols > 1
                im.strain_col = first(filter(!=(im.stress_col), 1:im.num_cols))
            end
            changed = true
        end

        sm_ref = Ref{Cdouble}(im.strain_mult)
        ym_ref = Ref{Cdouble}(im.stress_mult)
        if CImGui.InputDouble("Strain Multiplier", sm_ref, 0.0, 0.0, "%.6g",
                              CImGui.ImGuiInputTextFlags_EnterReturnsTrue)
            sm_ref[] != 0.0 && (im.strain_mult = sm_ref[]; changed = true)
        end
        if CImGui.InputDouble("Stress Multiplier", ym_ref, 0.0, 0.0, "%.6g",
                              CImGui.ImGuiInputTextFlags_EnterReturnsTrue)
            ym_ref[] != 0.0 && (im.stress_mult = ym_ref[]; changed = true)
        end
        changed && update_import_preview!(im)

        sr_ref = Ref{Cdouble}(im.strain_rate)
        if CImGui.InputDouble("Strain Rate [1/s]", sr_ref, 0.0, 0.0, "%.4g",
                              CImGui.ImGuiInputTextFlags_EnterReturnsTrue)
            im.strain_rate = max(1e-12, sr_ref[])
        end

        tt_ref = Ref{Bool}(im.is_true_stress)
        if CImGui.Checkbox("Data is true stress", tt_ref)
            im.is_true_stress = tt_ref[]
        end

        # Preview Plot
        if ImPlot.BeginPlot("##ImportPreview", "Strain", "Stress", CImGui.ImVec2(520, 300))
            if !isempty(im.strain)
                ImPlot.PlotLine("Data", im.strain, im.stress)
            end
            if !isempty(im.abnormal_indices)
                ax = im.strain[im.abnormal_indices]
                ay = im.stress[im.abnormal_indices]
                ab_spec = ImPlot.ImPlotSpec(;
                    Marker = ImPlot.ImPlotMarker_Cross,
                    MarkerSize = 6.0f0,
                    LineColor = CImGui.ImVec4(0.95f0, 0.1f0, 0.1f0, 1.0f0),
                )
                ImPlot.PlotScatter("Abnormal ($(length(im.abnormal_indices)))", ax, ay; spec = ab_spec)
            end
            ImPlot.EndPlot()
        end

        if CImGui.Button("Clean Abnormal Points")
            clean_import_data!(im)
        end
        CImGui.SameLine()
        if CImGui.Button("Import")
            commit_import!(state, im)
            CImGui.CloseCurrentPopup()
        end
        CImGui.SameLine()
        if CImGui.Button("Cancel")
            state.import_modal = nothing
            CImGui.CloseCurrentPopup()
        end

        CImGui.EndPopup()
    end
    return nothing
end
