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
include("ui/app.jl")

export launch_gui
export engineering_to_true, true_to_engineering
export get_modulus
export get_hardening_portion
export toein_compensate
export read_stress_strain_data
export CurveDataset, AppState, ImportModalState, BezierEditState
export active_dataset, recompute_dataset!, update_dirty!
export make_initial_state, render_plot!, render_frame!

@setup_workload begin
    @compile_workload begin
        launch_gui(; precompile_run = true)
    end
end

end # module StressStrain
