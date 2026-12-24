module StressStrain

using DelimitedFiles, StaticArrays, DataInterpolations, Optim, LinearAlgebra
using CSV, DataFrames
using RegularizationTools
using CImGui
using ImPlot
using GLFW
using ModernGL
using NativeFileDialog

include("data_prep.jl")
include("hardening_laws.jl")
include("state.jl")
include("export.jl")
include("ui/bezier_editor.jl")
include("ui/import_modal.jl")
include("ui/controls.jl")
include("ui/app.jl")

export launch_gui
export engineering_to_true, true_to_engineering
export get_modulus
export get_hardening_portion
export toein_compensate
export read_stress_strain_data
export CurveDataset, AppState, ImportModalState, BezierEditState, ExportCardModalState
export active_dataset, recompute_dataset!, update_dirty!, validate_state!
export make_initial_state, render_plot!, render_frame!
export open_import_modal!, commit_import!, clean_import_data!
export init_bezier_state, apply_bezier_to_dataset!, piecewise_cubic_bezier
export check_monotonicity, count_inflections, check_rate_ordering
export fit_constrained_hardening, fit_multirate_curves
export ISpline, FittedISplineHardening, FittedSplineHardening
export export_dataset_csv, export_multirate_card, export_material_card, unit_scales

"""
    main(args::Vector{String}) -> Cint

CLI entrypoint for the `ssfit` Julia app.
"""
function (@main)(args::Vector{String})
    if "--help" in args || "-h" in args
        println("Usage: ssfit [file1 file2 ...]")
        println("Launch the StressStrain interactive curve fitting GUI.")
        return 0
    end
    files = filter(isfile, args)
    launch_gui(; initial_files = files)
    return 0
end

# PrecompileTools workload deactivated for now during CImGui transition.

end # module StressStrain
