"""
    export_dataset_csv(ds::CurveDataset, folder::AbstractString, density::Int, delim::Char;
                       export_true::Bool = true, export_hardening::Bool = true)

Export a single `CurveDataset`'s true stress and fitted hardening curve to CSV files.
"""
function export_dataset_csv(ds::CurveDataset, folder::AbstractString, density::Int, delim::Char;
                            export_true::Bool = true, export_hardening::Bool = true)
    mkpath(folder)
    if export_hardening && ds.hardening_fitter !== nothing && ds.max_plastic_strain > 0
        tout = collect(LinRange(0.0, ds.max_plastic_strain, density))
        sout = Float64.(ds.hardening_fitter.(tout))
        writedlm(joinpath(folder, "$(ds.name)_hardening.csv"), [tout sout], delim)
    end
    if export_true && !isempty(ds.true_strain)
        writedlm(joinpath(folder, "$(ds.name)_true_stress.csv"),
                 [ds.true_strain ds.true_stress], delim)
    end
    return nothing
end

"""
    export_multirate_card(state::AppState; folder = state.export_folder,
                          density = state.export_density, delim = state.export_delim) -> String

Export a combined multi-strain-rate hardening table suitable for J2 plasticity
material cards (`plastic_strain` column followed by one stress column per strain rate,
sorted in ascending strain-rate order). Returns the written file path.
"""
function export_multirate_card(state::AppState;
                               folder::AbstractString = state.export_folder,
                               density::Int = state.export_density,
                               delim::Char = state.export_delim)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")

    sort!(valid; by = d -> d.strain_rate)
    mkpath(folder)

    emax = maximum(d -> d.max_plastic_strain, valid)
    eps_grid = collect(LinRange(0.0, emax, density))

    df = DataFrame(; plastic_strain = eps_grid)
    for (idx, ds) in enumerate(valid)
        col_name = Symbol("sr_$(ds.strain_rate)_$(idx)")
        df[!, col_name] = Float64.(ds.hardening_fitter.(eps_grid))
    end

    outpath = joinpath(folder, "$(state.material_name)_multirate_card.csv")
    CSV.write(outpath, df; delim = delim)
    return outpath
end
