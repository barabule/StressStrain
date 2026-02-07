module StressStrain

using DelimitedFiles, StaticArrays, DataInterpolations, Optim, LinearAlgebra
using CSV, DataFrames
using RegularizationTools
using GLMakie
using Observables
import GLMakie.GLFW
using PrecompileTools: @setup_workload, @compile_workload

include("data_prep.jl")
include("hardening_laws.jl")
include("bezier.jl")
include("data_gui.jl")
include("gui.jl")
include("alternate.jl")


export launch_gui
export engineering_to_true, true_to_engineering
export get_modulus
export get_hardening_portion
export toein_compensate
export read_stress_strain_data


@setup_workload begin
    
    @compile_workload begin
        launch_gui(; precompile_run = true) #auto closes
        
    end
end

end # module StressStrain
