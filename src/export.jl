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

const SOLVER_MODELS = Dict{String, Vector{String}}(
    "LS-DYNA" => ["MAT_024", "MAT_089"],
    "Radioss / OpenCourant" => ["LAW36"],
    "ANSYS APDL" => ["MISO"],
    "ANSYS Engineering Data" => ["XML"],
    "PAM-CRASH" => ["MAT103"],
    "Abaqus" => ["PLASTIC"],
    "Nastran / OptiStruct" => ["MATS1"],
    "None" => ["CSV", "Tab Delimited", "Space Delimited", "Semicolon Delimited"],
)

solver_file_filter(::Val{Symbol("LS-DYNA")}) = "k"
solver_file_filter(::Val{Symbol("Radioss / OpenCourant")}) = "rad"
solver_file_filter(::Val{Symbol("ANSYS APDL")}) = "inp"
solver_file_filter(::Val{Symbol("ANSYS Engineering Data")}) = "xml"
solver_file_filter(::Val{Symbol("PAM-CRASH")}) = "pc"
solver_file_filter(::Val{Symbol("Abaqus")}) = "inp"
solver_file_filter(::Val{Symbol("Nastran / OptiStruct")}) = "fem"
solver_file_filter(::Val{:None}, ::Val{:CSV}) = "csv"
solver_file_filter(::Val{:None}, ::Val{Symbol("Tab Delimited")}) = "tsv"
solver_file_filter(::Val{:None}, ::Val{Symbol("Space Delimited")}) = "txt"
solver_file_filter(::Val{:None}, ::Val{Symbol("Semicolon Delimited")}) = "csv"
solver_file_filter(::Val{:None}) = "csv"
solver_file_filter(solver::AbstractString) = solver_file_filter(Val(Symbol(solver)))
solver_file_filter(solver::AbstractString, model::AbstractString) =
    solver == "None" ? solver_file_filter(Val(:None), Val(Symbol(model))) : solver_file_filter(Val(Symbol(solver)))

_text_delim(::Val{:CSV}) = ','
_text_delim(::Val{Symbol("Tab Delimited")}) = '\t'
_text_delim(::Val{Symbol("Space Delimited")}) = ' '
_text_delim(::Val{Symbol("Semicolon Delimited")}) = ';'

const LENGTH_UNITS = Dict("mm" => 1.0, "m" => 1e-3, "cm" => 0.1, "in" => 1.0 / 25.4)
const TIME_UNITS   = Dict("s" => 1.0, "ms" => 1e3)
const MASS_UNITS   = Dict("tonne" => 1.0, "kg" => 1e3, "g" => 1e6)

"""
    unit_scales(length_unit::String, time_unit::String, mass_unit::String)

Compute multiplicative scaling factors `(; density, strain_rate, stress)` from
internal app units (`mm`, `s`, `tonne`, `MPa`, `N`) to the target unit system.
"""
function unit_scales(length_unit::String, time_unit::String, mass_unit::String)
    L = LENGTH_UNITS[length_unit]
    T = TIME_UNITS[time_unit]
    M = MASS_UNITS[mass_unit]
    return (
        density = M / (L^3),
        strain_rate = 1.0 / T,
        stress = M / (L * T^2),
    )
end

function _fmt_dyna_int(val::Integer)
    s = string(val)
    return length(s) >= 10 ? s[1:10] : lpad(s, 10)
end

function _fmt_dyna_float(val::Real)
    s = string(round(Float64(val); sigdigits = 6))
    if length(s) > 10
        # Compact scientific notation fitting 10 chars
        s = replace(s, "e+0" => "e+", "e-0" => "e-", "e+" => "e")
        if length(s) > 10
            s = string(round(Float64(val); sigdigits = 4))
            s = replace(s, "e+0" => "e+", "e-0" => "e-")
        end
        length(s) > 10 && (s = s[1:10])
    end
    return lpad(s, 10)
end

function _write_define_curve(io::IO, lcid::Int, title::String, eps::Vector{Float64}, sig::Vector{Float64})
    println(io, "*DEFINE_CURVE_TITLE")
    println(io, title)
    println(io, "\$#    lcid      sidr       sfa       sfo      offa      offo    dattyp     lcint")
    println(io, _fmt_dyna_int(lcid),
                _fmt_dyna_int(0),
                _fmt_dyna_float(1.0),
                _fmt_dyna_float(1.0),
                _fmt_dyna_float(0.0),
                _fmt_dyna_float(0.0),
                _fmt_dyna_int(0),
                _fmt_dyna_int(0))
    println(io, "\$#                a1                  o1")
    for (e, s) in zip(eps, sig)
        println(io, lpad(string(round(e; sigdigits = 8)), 20),
                    lpad(string(round(s; sigdigits = 8)), 20))
    end
end

"""
    export_material_card(state::AppState, card::ExportCardModalState;
                         folder = state.export_folder,
                         density = state.export_density) -> String

Export a solver material card for all visible, fitted datasets in `state`
using the unit system and parameters configured in `card`. Returns the written file path.
"""
function export_material_card(state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    return export_material_card(Val(Symbol(card.solver)), Val(Symbol(card.model)),
                                state, card; outpath = outpath, folder = folder, density = density)
end

function _write_lsdyna_curves_or_table(curve_fn::Function, io::IO, valid::Vector{CurveDataset},
                                        card::ExportCardModalState, scales, density::Int)
    if length(valid) == 1
        ds = first(valid)
        x, y = curve_fn(ds, density, scales)
        _write_define_curve(io, card.cid_offset, "$(card.title) - $(ds.name)", x, y)
    else
        println(io, "*DEFINE_TABLE_2D")
        println(io, "\$#    tbid       sfa      offa")
        println(io, _fmt_dyna_int(card.cid_offset),
                    _fmt_dyna_float(1.0),
                    _fmt_dyna_float(0.0))
        println(io, "\$#             value      lcid")
        for (idx, ds) in enumerate(valid)
            sr_scaled = ds.strain_rate * scales.strain_rate
            sr_val = card.log_strain_rate ? log(sr_scaled) : sr_scaled
            lcid = card.cid_offset + idx
            println(io, lpad(string(round(sr_val; sigdigits = 8)), 20),
                        _fmt_dyna_int(lcid))
        end

        for (idx, ds) in enumerate(valid)
            lcid = card.cid_offset + idx
            x, y = curve_fn(ds, density, scales)
            _write_define_curve(io, lcid, "$(card.title) - $(ds.name) (sr=$(ds.strain_rate)/s)", x, y)
        end
    end
    return nothing
end

function export_material_card(::Val{Symbol("LS-DYNA")}, ::Val{:MAT_024},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    active_ds = active_dataset(state)
    ref_ds = (active_ds !== nothing && active_ds in valid) ? active_ds : first(valid)
    e_mod = ref_ds.e_modulus * scales.stress
    ep_max = minimum(d -> d.max_plastic_strain, valid)
    eps_grid = collect(LinRange(0.0, ep_max, density))

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_mat24.k")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    open(outpath, "w") do io
        println(io, "*KEYWORD")
        println(io, "*MAT_PIECEWISE_LINEAR_PLASTICITY_TITLE")
        println(io, card.title)
        println(io, "\$#     mid        ro         e        pr      sigy      etan      fail      tdel")
        println(io, _fmt_dyna_int(card.mid),
                    _fmt_dyna_float(ro),
                    _fmt_dyna_float(e_mod),
                    _fmt_dyna_float(card.poisson),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0))
        println(io, "\$#       c         p      lcss      lcsr        vp")
        vp_val = card.viscoplastic ? 1.0 : 0.0
        println(io, _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_int(card.cid_offset),
                    _fmt_dyna_int(0),
                    _fmt_dyna_float(vp_val))
        println(io, "\$#    eps1      eps2      eps3      eps4      eps5      eps6      eps7      eps8")
        println(io, repeat(_fmt_dyna_float(0.0), 8))
        println(io, "\$#     es1       es2       es3       es4       es5       es6       es7       es8")
        println(io, repeat(_fmt_dyna_float(0.0), 8))

        _write_lsdyna_curves_or_table(io, valid, card, scales, density) do ds, n, sc
            sig = Float64.(ds.hardening_fitter.(eps_grid)) .* sc.stress
            (eps_grid, sig)
        end

        println(io, "*END")
    end

    return outpath
end

function export_material_card(::Val{Symbol("LS-DYNA")}, ::Val{:MAT_089},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.e_modulus > 0 && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    e_mod = maximum(d -> d.e_modulus, valid) * scales.stress
    et_max = minimum(d -> d.max_plastic_strain + Float64(d.hardening_fitter(d.max_plastic_strain)) / d.e_modulus, valid)
    et_grid = collect(LinRange(0.0, et_max, density))

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_mat89.k")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    open(outpath, "w") do io
        println(io, "*KEYWORD")
        println(io, "*MAT_PLASTICITY_POLYMER_TITLE")
        println(io, card.title)
        println(io, "\$#     mid        ro         e        pr      fail      tdel         c         p")
        println(io, _fmt_dyna_int(card.mid),
                    _fmt_dyna_float(ro),
                    _fmt_dyna_float(e_mod),
                    _fmt_dyna_float(card.poisson),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0))
        println(io, "\$#    lcss      lcsr        vp      beta     eflag")
        vp_val = card.viscoplastic ? 1.0 : 0.0
        println(io, _fmt_dyna_int(card.cid_offset),
                    _fmt_dyna_int(0),
                    _fmt_dyna_float(vp_val),
                    _fmt_dyna_float(0.0),
                    _fmt_dyna_float(0.0))

        _write_lsdyna_curves_or_table(io, valid, card, scales, density) do ds, n, sc
            et_d, sf_d = reconstructed_true_stress_curve(ds, max(n, 200))
            itp = LinearInterpolation(sf_d, et_d)
            sf_shared = Float64.(itp.(et_grid)) .* sc.stress
            (et_grid, sf_shared)
        end

        println(io, "*END")
    end

    return outpath
end

function _fmt_rad20(val::Real)
    return lpad(string(round(Float64(val); sigdigits = 8)), 20)
end

function export_material_card(::Val{Symbol("Radioss / OpenCourant")}, ::Val{:LAW36},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    active_ds = active_dataset(state)
    ref_ds = (active_ds !== nothing && active_ds in valid) ? active_ds : first(valid)
    e_mod = ref_ds.e_modulus * scales.stress
    ep_max = minimum(d -> d.max_plastic_strain, valid)
    eps_grid = collect(LinRange(0.0, ep_max, density))

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_law36.rad")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    n_funct = length(valid)
    vp_flag = card.viscoplastic ? 1 : 0

    open(outpath, "w") do io
        println(io, "#RADIOSS STARTER")
        println(io, "/MAT/LAW36/$(card.mid)")
        println(io, card.title)
        println(io, "#              RHO_I")
        println(io, _fmt_rad20(ro))
        println(io, "#                  E                  nu           Eps_p_max               Eps_t               Eps_m")
        println(io, _fmt_rad20(e_mod), _fmt_rad20(card.poisson), _fmt_rad20(0.0), _fmt_rad20(0.0), _fmt_rad20(0.0))
        println(io, "#  N_funct             F_scale             Eps_dot       ICC  F_smooth              C_hard      I_VP")
        println(io, _fmt_dyna_int(n_funct),
                    _fmt_rad20(1.0),
                    _fmt_rad20(0.0),
                    _fmt_dyna_int(0),
                    _fmt_dyna_int(0),
                    _fmt_rad20(0.0),
                    _fmt_dyna_int(vp_flag))

        # Curve IDs (10 chars each, up to 10 per line)
        println(io, "#  fct_IDs")
        for (idx, _) in enumerate(valid)
            lcid = card.cid_offset + idx - 1
            print(io, _fmt_dyna_int(lcid))
            (idx % 10 == 0 || idx == n_funct) && println(io)
        end

        # Strain rates (20 chars each, up to 5 per line)
        println(io, "#  Eps_dot_i")
        for (idx, ds) in enumerate(valid)
            sr_scaled = ds.strain_rate * scales.strain_rate
            sr_val = card.log_strain_rate ? log(sr_scaled) : sr_scaled
            print(io, _fmt_rad20(sr_val))
            (idx % 5 == 0 || idx == n_funct) && println(io)
        end

        for (idx, ds) in enumerate(valid)
            lcid = card.cid_offset + idx - 1
            sig = Float64.(ds.hardening_fitter.(eps_grid)) .* scales.stress
            println(io, "/FUNCT/$(lcid)")
            println(io, "$(card.title) - $(ds.name) (sr=$(ds.strain_rate)/s)")
            println(io, "#                  X                   Y")
            for (e, s) in zip(eps_grid, sig)
                println(io, _fmt_rad20(e), _fmt_rad20(s))
            end
        end

        println(io, "/END")
    end

    return outpath
end

function export_material_card(::Val{Symbol("ANSYS APDL")}, ::Val{:MISO},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.e_modulus > 0 && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    active_ds = active_dataset(state)
    ref_ds = (active_ds !== nothing && active_ds in valid) ? active_ds : first(valid)

    if card.use_true_stress
        e_mod = maximum(d -> d.e_modulus, valid) * scales.stress
        x_max = minimum(d -> d.max_plastic_strain + Float64(d.hardening_fitter(d.max_plastic_strain)) / d.e_modulus, valid)
    else
        e_mod = ref_ds.e_modulus * scales.stress
        x_max = minimum(d -> d.max_plastic_strain, valid)
    end
    x_grid = collect(LinRange(0.0, x_max, density))

    curves_y = Vector{Vector{Float64}}(undef, length(valid))
    for (idx, ds) in enumerate(valid)
        if card.use_true_stress
            et_d, sf_d = reconstructed_true_stress_curve(ds, max(density, 200))
            itp = LinearInterpolation(sf_d, et_d)
            curves_y[idx] = Float64.(itp.(x_grid)) .* scales.stress
        else
            curves_y[idx] = Float64.(ds.hardening_fitter.(x_grid)) .* scales.stress
        end
    end

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_miso.inp")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    open(outpath, "w") do io
        println(io, "! ANSYS APDL Material Card: $(card.title)")
        println(io, "/PREP7")
        println(io, "MP,EX,$(card.mid),$(round(e_mod; sigdigits = 8))")
        println(io, "MP,PRXY,$(card.mid),$(round(card.poisson; sigdigits = 6))")
        println(io, "MP,DENS,$(card.mid),$(round(ro; sigdigits = 8))")
        println(io, "TB,MISO,$(card.mid),1,$(length(x_grid))")
        println(io, "TBTEMP,0.0")
        for (x, y) in zip(x_grid, curves_y[1])
            println(io, "TBPT,,$(round(x; sigdigits = 8)),$(round(y; sigdigits = 8))")
        end

        if length(valid) > 1
            ref_mean = max(1e-12, sum(curves_y[1]) / length(curves_y[1]))
            println(io, "TB,RATE,$(card.mid),1,$(length(valid))")
            println(io, "TBTEMP,0.0")
            for (idx, ds) in enumerate(valid)
                sr_scaled = ds.strain_rate * scales.strain_rate
                sr_val = card.log_strain_rate ? log(sr_scaled) : sr_scaled
                rate_scale = (sum(curves_y[idx]) / length(curves_y[idx])) / ref_mean
                println(io, "TBPT,,$(round(sr_val; sigdigits = 8)),$(round(rate_scale; sigdigits = 8))")
            end
        end
    end

    return outpath
end

function _xml_escape(s::AbstractString)
    s = replace(s, "&" => "&amp;")
    s = replace(s, "<" => "&lt;")
    s = replace(s, ">" => "&gt;")
    s = replace(s, "\"" => "&quot;")
    s = replace(s, "'" => "&apos;")
    return s
end

function _resolve_single_curve(state::AppState, valid::Vector{CurveDataset}, card::ExportCardModalState)
    if card.selected_curve_id > 0
        idx = findfirst(d -> d.id == card.selected_curve_id, valid)
        idx !== nothing && return valid[idx]
    end
    active_ds = active_dataset(state)
    if active_ds !== nothing && active_ds in valid
        return active_ds
    end
    return first(valid)
end

function export_material_card(::Val{Symbol("ANSYS Engineering Data")}, ::Val{:XML},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.e_modulus > 0 && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    ds = _resolve_single_curve(state, valid, card)

    # Ansys Engineering Data units: mm, sec, MPa, density in kg/m^3
    # Internal app units are mm, s, tonne, MPa, N; card.density is in g/cm^3 (1 g/cm^3 = 1000 kg/m^3)
    ro_kg_m3 = round(card.density * 1000.0; sigdigits = 8)
    e_mod_mpa = round(ds.e_modulus; sigdigits = 8)
    poisson = round(card.poisson; sigdigits = 6)

    eps = collect(LinRange(0.0, ds.max_plastic_strain, density))
    sig_mpa = Float64.(ds.hardening_fitter.(eps))
    eps_str = join((string(round(e; sigdigits = 8)) for e in eps), ",")
    sig_str = join((string(round(s; sigdigits = 8)) for s in sig_mpa), ",")

    mat_name = isempty(strip(card.title)) ? state.material_name : card.title
    safe_name = _xml_escape(mat_name)
    safe_desc = _xml_escape("Exported from StressStrain ($(ds.name), sr=$(ds.strain_rate)/s)")

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(mat_name, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_ansys.xml")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    open(outpath, "w") do io
        println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
        println(io, "<EngineeringData version=\"24.2.0.219\" versiondate=\"01/01/2025\">")
        println(io, "  <Materials>")
        println(io, "    <MatML_Doc>")
        println(io, "      <Material>")
        println(io, "        <BulkDetails>")
        println(io, "          <Name>$(safe_name)</Name>")
        println(io, "          <Description>$(safe_desc)</Description>")
        println(io, "          <PropertyData property=\"pr0\">")
        println(io, "            <Data format=\"string\">-</Data>")
        println(io, "            <ParameterValue parameter=\"pa0\" format=\"float\">")
        println(io, "              <Data>$(ro_kg_m3)</Data>")
        println(io, "              <Qualifier name=\"Variable Type\">Dependent</Qualifier>")
        println(io, "              <Qualifier name=\"Localized Name\">Density</Qualifier>")
        println(io, "            </ParameterValue>")
        println(io, "          </PropertyData>")
        println(io, "          <PropertyData property=\"pr1\">")
        println(io, "            <Data format=\"string\">-</Data>")
        println(io, "            <Qualifier name=\"Derive from\">Young&apos;s Modulus and Poisson&apos;s Ratio</Qualifier>")
        println(io, "            <ParameterValue parameter=\"pa1\" format=\"float\">")
        println(io, "              <Data>$(e_mod_mpa)</Data>")
        println(io, "              <Qualifier name=\"Variable Type\">Dependent</Qualifier>")
        println(io, "              <Qualifier name=\"Localized Name\">Young&apos;s Modulus</Qualifier>")
        println(io, "            </ParameterValue>")
        println(io, "            <ParameterValue parameter=\"pa2\" format=\"float\">")
        println(io, "              <Data>$(poisson)</Data>")
        println(io, "              <Qualifier name=\"Variable Type\">Dependent</Qualifier>")
        println(io, "              <Qualifier name=\"Localized Name\">Poisson&apos;s Ratio</Qualifier>")
        println(io, "            </ParameterValue>")
        println(io, "          </PropertyData>")
        println(io, "          <PropertyData property=\"pr2\">")
        println(io, "            <Data format=\"string\">-</Data>")
        println(io, "            <ParameterValue parameter=\"pa3\" format=\"float\">")
        println(io, "              <Data>$(sig_str)</Data>")
        println(io, "              <Qualifier name=\"Variable Type\">Dependent</Qualifier>")
        println(io, "              <Qualifier name=\"Localized Name\">Stress</Qualifier>")
        println(io, "            </ParameterValue>")
        println(io, "            <ParameterValue parameter=\"pa4\" format=\"float\">")
        println(io, "              <Data>$(eps_str)</Data>")
        println(io, "              <Qualifier name=\"Variable Type\">Independent</Qualifier>")
        println(io, "              <Qualifier name=\"Localized Name\">Plastic Strain</Qualifier>")
        println(io, "            </ParameterValue>")
        println(io, "          </PropertyData>")
        println(io, "        </BulkDetails>")
        println(io, "      </Material>")
        println(io, "      <Metadata>")
        println(io, "        <PropertyDetails id=\"pr0\">")
        println(io, "          <Unitless />")
        println(io, "          <Name>Density</Name>")
        println(io, "        </PropertyDetails>")
        println(io, "        <PropertyDetails id=\"pr1\">")
        println(io, "          <Unitless />")
        println(io, "          <Name>Isotropic Elasticity</Name>")
        println(io, "        </PropertyDetails>")
        println(io, "        <PropertyDetails id=\"pr2\">")
        println(io, "          <Unitless />")
        println(io, "          <Name>Multilinear Isotropic Hardening</Name>")
        println(io, "        </PropertyDetails>")
        println(io, "        <ParameterDetails id=\"pa0\">")
        println(io, "          <Units name=\"kg m^-3\">")
        println(io, "            <Unit>")
        println(io, "              <Name>kg</Name>")
        println(io, "            </Unit>")
        println(io, "            <Unit power=\"-3\">")
        println(io, "              <Name>m</Name>")
        println(io, "            </Unit>")
        println(io, "          </Units>")
        println(io, "          <Name>Density</Name>")
        println(io, "        </ParameterDetails>")
        println(io, "        <ParameterDetails id=\"pa1\">")
        println(io, "          <Units name=\"MPa\">")
        println(io, "            <Unit>")
        println(io, "              <Name>MPa</Name>")
        println(io, "            </Unit>")
        println(io, "          </Units>")
        println(io, "          <Name>Young&apos;s Modulus</Name>")
        println(io, "        </ParameterDetails>")
        println(io, "        <ParameterDetails id=\"pa2\">")
        println(io, "          <Unitless />")
        println(io, "          <Name>Poisson&apos;s Ratio</Name>")
        println(io, "        </ParameterDetails>")
        println(io, "        <ParameterDetails id=\"pa3\">")
        println(io, "          <Units name=\"MPa\">")
        println(io, "            <Unit>")
        println(io, "              <Name>MPa</Name>")
        println(io, "            </Unit>")
        println(io, "          </Units>")
        println(io, "          <Name>Stress</Name>")
        println(io, "        </ParameterDetails>")
        println(io, "        <ParameterDetails id=\"pa4\">")
        println(io, "          <Units name=\"mm mm^-1\">")
        println(io, "            <Unit>")
        println(io, "              <Name>mm</Name>")
        println(io, "            </Unit>")
        println(io, "            <Unit power=\"-1\">")
        println(io, "              <Name>mm</Name>")
        println(io, "            </Unit>")
        println(io, "          </Units>")
        println(io, "          <Name>Plastic Strain</Name>")
        println(io, "        </ParameterDetails>")
        println(io, "      </Metadata>")
        println(io, "    </MatML_Doc>")
        println(io, "  </Materials>")
        println(io, "</EngineeringData>")
    end

    return outpath
end

function _fmt_pc16(val::Real)
    return lpad(string(round(Float64(val); sigdigits = 8)), 16)
end

function export_material_card(::Val{Symbol("PAM-CRASH")}, ::Val{:MAT103},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    active_ds = active_dataset(state)
    ref_ds = (active_ds !== nothing && active_ds in valid) ? active_ds : first(valid)
    e_mod = ref_ds.e_modulus * scales.stress
    ep_max = minimum(d -> d.max_plastic_strain, valid)
    eps_grid = collect(LinRange(0.0, ep_max, density))

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_mat103.pc")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    open(outpath, "w") do io
        println(io, "\$ PAM-CRASH Material Card: $(card.title)")
        println(io, "MATER / $(card.mid) / 103")
        println(io, "NAME $(card.title)")
        println(io, "\$#          RHO0               E              NU")
        println(io, _fmt_pc16(ro), _fmt_pc16(e_mod), _fmt_pc16(card.poisson))
        println(io, "\$#         ITYPE           NFUNC             IVP")
        itype = length(valid) == 1 ? 1 : 2
        ivp = card.viscoplastic ? 1 : 0
        println(io, _fmt_dyna_int(itype), _fmt_dyna_int(length(valid)), _fmt_dyna_int(ivp))

        for (idx, ds) in enumerate(valid)
            lcid = card.cid_offset + idx - 1
            sr_scaled = ds.strain_rate * scales.strain_rate
            sr_val = card.log_strain_rate ? log(sr_scaled) : sr_scaled
            println(io, _fmt_pc16(sr_val), _fmt_dyna_int(lcid))
        end

        for (idx, ds) in enumerate(valid)
            lcid = card.cid_offset + idx - 1
            sig = Float64.(ds.hardening_fitter.(eps_grid)) .* scales.stress
            println(io, "FUNCT / $(lcid)")
            println(io, "NAME $(card.title) - $(ds.name) (sr=$(ds.strain_rate)/s)")
            for (e, s) in zip(eps_grid, sig)
                println(io, _fmt_pc16(e), _fmt_pc16(s))
            end
        end

        println(io, "END")
    end

    return outpath
end

function export_material_card(::Val{Symbol("Abaqus")}, ::Val{:PLASTIC},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    active_ds = active_dataset(state)
    ref_ds = (active_ds !== nothing && active_ds in valid) ? active_ds : first(valid)
    e_mod = ref_ds.e_modulus * scales.stress
    ep_max = minimum(d -> d.max_plastic_strain, valid)
    eps_grid = collect(LinRange(0.0, ep_max, density))

    safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
    if outpath === nothing
        mkpath(folder)
        outpath = joinpath(folder, "$(safe_title)_abaqus.inp")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    curves_sig = [Float64.(ds.hardening_fitter.(eps_grid)) .* scales.stress for ds in valid]

    open(outpath, "w") do io
        println(io, "** Abaqus Material Card: $(card.title)")
        println(io, "*MATERIAL, NAME=$(safe_title)")
        println(io, "*DENSITY")
        println(io, "$(round(ro; sigdigits = 8)),")
        println(io, "*ELASTIC")
        println(io, "$(round(e_mod; sigdigits = 8)), $(round(card.poisson; sigdigits = 6))")
        println(io, "*PLASTIC")
        for (e, s) in zip(eps_grid, curves_sig[1])
            println(io, "$(round(s; sigdigits = 8)), $(round(e; sigdigits = 8))")
        end

        if length(valid) > 1
            ref_mean = max(1e-12, sum(curves_sig[1]) / length(curves_sig[1]))
            println(io, "*RATE DEPENDENT, TYPE=YIELD RATIO")
            for (idx, ds) in enumerate(valid)
                sr_scaled = ds.strain_rate * scales.strain_rate
                sr_val = card.log_strain_rate ? log(sr_scaled) : sr_scaled
                rate_ratio = (sum(curves_sig[idx]) / length(curves_sig[idx])) / ref_mean
                println(io, "$(round(rate_ratio; sigdigits = 8)), $(round(sr_val; sigdigits = 8))")
            end
        end
    end

    return outpath
end

function export_material_card(::Val{Symbol("Nastran / OptiStruct")}, ::Val{:MATS1},
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    # Export the lowest strain-rate visible curve
    ds = first(valid)
    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    ro = card.density * 1e-9 * scales.density
    e_mod = ds.e_modulus * scales.stress

    eps = collect(LinRange(0.0, ds.max_plastic_strain, density))
    sig = Float64.(ds.hardening_fitter.(eps)) .* scales.stress
    sig_y0 = sig[1]

    if outpath === nothing
        mkpath(folder)
        safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
        outpath = joinpath(folder, "$(safe_title)_mats1.fem")
    else
        dir = dirname(outpath)
        !isempty(dir) && mkpath(dir)
    end

    open(outpath, "w") do io
        println(io, "\$ Nastran / OptiStruct Material Card: $(card.title) (lowest sr=$(ds.strain_rate)/s)")
        println(io, "BEGIN BULK")
        println(io, "MAT1,$(card.mid),$(round(e_mod; sigdigits = 8)),,$(round(card.poisson; sigdigits = 6)),$(round(ro; sigdigits = 8))")
        println(io, "MATS1,$(card.mid),$(card.cid_offset),PLASTIC,,1,1,$(round(sig_y0; sigdigits = 8))")
        println(io, "TABLES1,$(card.cid_offset)")
        pairs_per_line = 4
        for i in 1:pairs_per_line:length(eps)
            iend = min(i + pairs_per_line - 1, length(eps))
            fields = ["+" ]
            for j in i:iend
                push!(fields, string(round(eps[j]; sigdigits = 8)))
                push!(fields, string(round(sig[j]; sigdigits = 8)))
            end
            println(io, join(fields, ","))
        end
        println(io, "+,ENDT")
        println(io, "ENDDATA")
    end

    return outpath
end

function _write_delimited_table(path::AbstractString, headers::Vector{String},
                                cols::Vector{Vector{Float64}}, delim::Char)
    mat = hcat(cols...)
    open(path, "w") do io
        println(io, join(headers, delim))
        writedlm(io, mat, delim)
    end
    return path
end

function export_material_card(::Val{:None}, model_val::Val,
                              state::AppState, card::ExportCardModalState;
                              outpath::Union{Nothing, AbstractString} = nothing,
                              folder::AbstractString = state.export_folder,
                              density::Int = state.export_density)
    (card.export_hardening || card.export_true_stress_fit) ||
        error("Select at least one curve type to export.")

    valid = filter(d -> d.visible && d.hardening_fitter !== nothing && d.e_modulus > 0 && d.max_plastic_strain > 0,
                   state.datasets)
    isempty(valid) && error("No fitted visible datasets available to export.")
    sort!(valid; by = d -> d.strain_rate)

    scales = unit_scales(card.length_unit, card.time_unit, card.mass_unit)
    delim = _text_delim(model_val)
    ext = solver_file_filter(Val(:None), model_val)
    written = String[]

    if length(valid) == 1 || card.common_x_axis
        base = if outpath === nothing
            mkpath(folder)
            safe_title = replace(isempty(strip(card.title)) ? state.material_name : card.title, r"[^\w\-]" => "_")
            joinpath(folder, safe_title)
        else
            dir = dirname(outpath)
            !isempty(dir) && mkpath(dir)
            splitext(outpath)[1]
        end

        if card.export_hardening
            ep_max = minimum(d -> d.max_plastic_strain, valid)
            eps_grid = collect(LinRange(0.0, ep_max, density))
            headers = String["plastic_strain"]
            cols = Vector{Float64}[eps_grid]
            for (idx, ds) in enumerate(valid)
                push!(headers, "$(ds.name)_sr$(ds.strain_rate)_$(idx)")
                push!(cols, Float64.(ds.hardening_fitter.(eps_grid)) .* scales.stress)
            end
            p = "$(base)_hardening.$(ext)"
            _write_delimited_table(p, headers, cols, delim)
            push!(written, p)
        end

        if card.export_true_stress_fit
            et_max = minimum(d -> d.max_plastic_strain + Float64(d.hardening_fitter(d.max_plastic_strain)) / d.e_modulus, valid)
            et_grid = collect(LinRange(0.0, et_max, density))
            headers = String["true_strain"]
            cols = Vector{Float64}[et_grid]
            for (idx, ds) in enumerate(valid)
                et_d, sf_d = reconstructed_true_stress_curve(ds, max(density, 200))
                itp = LinearInterpolation(sf_d, et_d)
                push!(headers, "$(ds.name)_sr$(ds.strain_rate)_$(idx)")
                push!(cols, Float64.(itp.(et_grid)) .* scales.stress)
            end
            p = "$(base)_true_stress.$(ext)"
            _write_delimited_table(p, headers, cols, delim)
            push!(written, p)
        end
    else
        mkpath(folder)
        for ds in valid
            safe_name = replace(ds.name, r"[^\w\-]" => "_")
            if card.export_hardening
                eps = collect(LinRange(0.0, ds.max_plastic_strain, density))
                sig = Float64.(ds.hardening_fitter.(eps)) .* scales.stress
                p = joinpath(folder, "$(safe_name)_hardening.$(ext)")
                _write_delimited_table(p, ["plastic_strain", "stress"], [eps, sig], delim)
                push!(written, p)
            end
            if card.export_true_stress_fit
                et, sf = reconstructed_true_stress_curve(ds, density)
                p = joinpath(folder, "$(safe_name)_true_stress.$(ext)")
                _write_delimited_table(p, ["true_strain", "true_stress"], [et, sf .* scales.stress], delim)
                push!(written, p)
            end
        end
    end

    return first(written)
end
