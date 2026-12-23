

module Shit

using DataFrames
using CSV
using DataInterpolations

function read_stress_strain_data(fn::AbstractString; 
                        header=[:X1, :X2], 
                        skiprows = 0,
                        straincol = 1,
                        stresscol = 2,
                        istrue = false,
                        )
    
    df = CSV.read(fn, DataFrame; skiprows, header)

    @assert size(df, 2) >= 2 "File $fn needs to have more than 1 column!"

    transform!(df, [:X1, :X2] => ((x1, x2) -> __trn_func(x1, x2, straincol, stresscol, istrue)) 
                              => [:eng_strain, :eng_stress, :true_strain, :true_strain])

    

end


function __trn_func(x1, x2, straincol, stresscol, istrue)
    (strain, stress) = straincol ==1 ? (x1, x2) : (x2, x1)
    if istrue
        true_strain, true_stress = strain, stress
        eng_strain = exp.(true_strain) .- 1
        eng_stress = true_stress ./ (1 .+ true_strain)
    else
        eng_strain, eng_stress = strain, stress
        true_strain = log.(1 .+ eng_strain)
        true_stress = eng_stress .* (1 .+ eng_strain)
    end

    return (;eng_strain, eng_stress, true_strain, true_stress)
end


end #module