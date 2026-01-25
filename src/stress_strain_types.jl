


Base.@kwdef struct IncrementalRegressor{T<:Real}
    n              ::Int=0
    sum_x          ::T=T(0)
    sum_y          ::T=T(0)
    sum_squared_x  ::T=T(0)
    sum_xy         ::T=T(0)
    slope          ::T=T(0)
    intercept      ::T=T(0)
end


function add_point(IR::IncrementalRegressor{T}, p)
    x, y = T(p[1]), T(p[2])
    n, sum_x, sum_y, sum_squared_x, sum_xy = IR
    #add
    n += 1
    sum_x += x
    sum_y += y
    sum_squared_x += x * x
    sum_xy += x * y
    #recompute
    den = n * sum_squared_x - sum_x * sum_x
    
    intercept = (sum_y * sum_squared_x - sum_x * sum_xy) / den
    slope = (n * sum_xy - sum_x * sum_y) / den

    return IncrementalRegressor{T}( n,
                                    sum_x,
                                    sum_y,
                                    sum_squared_x,
                                    sum_xy,
                                    slope,
                                    intercept)
end


mutable struct StressStrainCurve{T<: Real}
    is_true   :: Bool
    strain    :: Vector{T}
    stress    :: Vector{T}

    function StressStrainCurve(it::Bool, eps::Vector{T1}, sig::Vector{T2}) where {T1, T2}
        T = promote_type(T1, T2)
        @assert length(eps) == length(sig) > 1 "Strain and stress vectors must be the same length!"
        @assert issorted(eps) "Strain vector must be sorted!"
        @assert sign(last(eps) - first(eps)) > 0 "Strain must be ascending!"
        @assert first(eps) >= 0 && first(sig)>= 0 "Strain and stress must be positive!"
        #add 0,0 if not present
        if !isapprox(first(eps), 0) || !isapprox(first(sig), 0)
            #toein
            s1, s2 = first(sig, 2)
            e1, e2 = first(eps, 2)
            slope = (s2 - s1) / (e2 - e1)
            el_strain = s1 / slope
            offset_strain = e1 - el_strain
            strain = vcat(T(0), T.(eps) .- offset_strain)
            stress = vcat(T(0, T.(sig)))
        else
            strain = T.(eps)
            stress = T.(sig)
        end
        return new{T}(it, strain, stress)
    end

end


function to_true(SS::StressStrainCurve)
    SS.is_true && return nothing
    SS.is_true = true
    for i in eachindex(SS.strain)
        SS.stress[i] *= 1 + SS.strain[i]
        SS.strain[i] = log(1 + SS.strain[i])
    end
    return nothing
end


function to_engineering(SS::StressStrainCurve)
    !SS.is_true && return nothing
    SS.is_true = false
    for i in eachindex(SS.strain)
        SS.stress[i] /= 1 + SS.strain[i]
        SS.strain[i] = exp(SS.strain[i] - 1)
    end
    return nothing
end


function compute_modulus(SS::StressStrainCurve{T}) where T
    
    #build E modulus incrementally
    e1, e2 = first(SS.strain, 2)
    s1, s2 = first(SS.stress, 2)
    IR = IncrementalRegressor{T}()
    for i in eachindex(SS.strain)
        IR_new = add_point(IR, (SS.strain[i], SS.stress[i]))
        if i!=firstindex(SS.strain)
            delta_slope = abs(IR_new.slope - E_old)
            
        end
        E_old = IR_new.slope
    end
end

function toein(SS::StressStrainCurve{T}, cut::T; 
                E_modulus = nothing::Union{Nothing, T}) where T

    # @assert zero(T) <= cut <= last(SS.strain) "Cut must be between 0 and the last strain value"
    !(zero(T) <= cut <= last(SS.strain)) && return SS #do nothing
    cut == 0 && return SS
    icut = findfirst(s -> s >= cut, SS.strain)
    new_strain = SS.strain[icut:end]
    new_stress = SS.stress[icut:end]
    if isnothing(E_modulus) #make the constructor do the work
        return StressStrainCurve(SS.is_true, new_strain, new_stress)
    end
    # toein with the E modulus
    @assert E_modulus > 0 "E modulus must be positive!"
    el_strain = first(new_stress) / E_modulus
    offset_strain = first(new_strain) - el_strain
    new_strain -= offset_strain
    return StressStrainCurve(SS.is_true, vcat(zero(T), new_strain), vcat(zero(T), new_stress))
end


function cutat(SS::StressStrainCurve{T}, cut::T) where T

    !(zero(T) <= cut <= last(SS.strain)) && return nothing

    idcut = lastindex(SS.strain)
    for i in reverse(eachindex(SS.strain))
        if SS.strain[i] < cut
            idcut = i 
            break
        end
    end
    deleteat!(SS.strain, idcut:lastindex(SS.strain))
    deleteat!(SS.stress, idcut:lastindex(SS.stress))
    return nothing
end