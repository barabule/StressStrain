module StressStrain

using DelimitedFiles, StaticArrays, DataInterpolations, Optim, LinearAlgebra
using CSV, DataFrames
using RegularizationTools
using CImGui
using ImPlot
using GLFW
using ModernGL
using PrecompileTools: @setup_workload, @compile_workload

include("data_prep.jl")
include("hardening_laws.jl")
include("state.jl")

export launch_gui
export engineering_to_true, true_to_engineering
export get_modulus
export get_hardening_portion
export toein_compensate
export read_stress_strain_data
export CurveDataset, AppState, ImportModalState, BezierEditState
export active_dataset, recompute_dataset!, update_dirty!

"""
    launch_gui(data = nothing; kwargs...)

Launch the StressStrain interactive GUI. (CImGui implementation in Phase 2.)
"""
function launch_gui(data = nothing; kwargs...)
    error("CImGui GUI is not yet implemented (scheduled for Phase 2).")
end

@setup_workload begin
    @compile_workload begin
        strain = collect(LinRange(0.0, 0.1, 20))
        stress = @. 100.0 * strain^0.16
        ds = CurveDataset(; id = 1, raw_strain = strain, raw_stress = stress)
        state = AppState(; datasets = [ds])
        update_dirty!(state)
    end
end

end # module StressStrain
