
### interface f(t, p) where p is a tuple of parameters
###none of these should work with negative t

function Swift(t, p)
    @assert length(p) >= 3 "p must have at least 3 elements!"
    @assert all(t .>= 0) "t must be positive" 
    K, ϵ0, n = p[1:3]
    return  @. K * abs(ϵ0 + t)^n
end


function Voce(t, p)
    @assert length(p) >= 3 "p must have at least 3 elements!"
    @assert all(t .>= 0) "t must be positive" 
    σ0, Rsat, ζ = p[1:3]

    return @. σ0 + Rsat * (1 - exp(-ζ * t))
end

function HockettSherby(t, p)
    @assert length(p) >= 4 "p must have at least 4 elements!"
    @assert all(t .>= 0) "t must be positive" 
    A, B, C, H = p[1:4]
    return @. A - B * exp(-C * abs(t)^H)
end

function StoughtonYoon(t, p)
    @assert length(p) >= 5 "p must have at least 5 elements!"
    @assert all(t .>= 0) "t must be positive" 
    A, B, C, m, D = p[1:5]
    return @. A - B * exp(-C * abs(t)^m) + D * t
end

function Hollomon(t ,p)
    @assert length(p)>=2 "p must have at least 2 elements!"
    @assert all(t .>= 0) "t must be positive" 
    K, n = p[1:2]
    return @. K * abs(t) ^ n
end


function Bilinear(t, p)
    @assert length(p)>=2 "p must have at least 2 elements!"
    @assert all(t .>= 0) "t must be positive" 
    sy, Etan = p[1:2]
    return @. sy + Etan * t
end


function SwiftVoce(t, p)
    @assert length(p) >= 8 "p must have at least 8 elements"
    @assert all(t .>= 0) "t must be positive" 
    w1, w2, K, ϵ0, n, σ0, Rsat, ζ = p[1:8]
    return @. w1 * (K * abs(ϵ0 + t)^n) + 
              w2 * (σ0 + Rsat * (1 - exp(-ζ * t)))
end


function RamberOsgoodAlternativeReparametrized(t, p)
    @assert length(p)>=4 "p must have at least 4 elements!"
    σy, ϵy, b, r = p[1:4]

    ϵbar = @. t / ϵy
    σbar = @. b * ϵbar + (1 - b) * ϵbar / (1 + abs(ϵbar) ^ r) ^ (1 / r)
    return @. σbar * σy   
end


function RambergOsgood(t, p; offset = 2e-3, E = 1.0, maxiter = 50)
    @assert length(p) >= 2 "p must have at least 2 elements!"
    n, sigy = p[1:2]

    alpha = offset * E/sigy
    return @. find_RO_stress(t, E, sigy, n, alpha; maxiter)
end

function find_RO_stress(t, E, sigy, n, alpha; 
        maxiter = 20, 
        abstol = 1e-8, #abs error tolerance
        dtol = 1e-12, #derivative tolerance
        ctol = 1e-4, #convergence tolerance
        sig0 = E * t, #first guess
        ) 
    
    @assert t>=0 "Strain must be positive!"
    @assert E > 0 "E modulus must be positive!"
    @assert sigy >0 "Yield stress must be positive!"
    

    sig = sig0
    for it in 1:maxiter
        fval, dval = RO_with_derivative(sig, E, sigy, n, alpha)
        if abs(fval) < abstol
            return sig
        end
        if abs(dval) < dtol
            @warn "Derivate almost 0; cannot converge!"
            return sig
        end

        sig_new = sig  - fval / dval

        relative_change = abs(sig_new - sig) / sig
        if relative_change < ctol #convergence
            return sig_new
        end
        sig = sig_new
    end
    @warn "Maximum iterations ($max_iter) reached!"
    return sig 
end


function RO_with_derivative(sigma, E, sigy, n, alpha)
    elastic_strain = sigma / E
    plastic_strain = alpha * (sigma / E) * (sigma / sigy)^n
    total_strain = elastic_strain + plastic_strain

    d_elastic = 1/E
    d_plastic = (alpha * n / (E * sigy ^ (n -1))) * sigma ^ (n-1)
    d_total = d_elastic + d_plastic

    return (total_strain, d_total)
end



function make_interpolant(func, data; alg = NelderMead())
    @assert haskey(data, :strain) && haskey(data, :stress) "data must have strain and stress fields !"
    if func == Swift || func == Voce
        p0 = [100.0, 1e-3, 0.2]
        lb = zeros(3)
        ub = [Inf, Inf, Inf]
        return Curvefit(data.stress, data.strain, func, p0, alg, true, lb, ub; extrapolate = true)
    elseif func == HockettSherby
        p0 = [50.0, 100.0, 1.0, 0.3]
        lb = zeros(4)
        ub = fill(Inf, 4)
        return Curvefit(data.stress, data.strain, func, p0, alg, true, lb, ub; extrapolate = true)
    elseif func == StoughtonYoon
        p0 = [50.0, 100.0, 1.0, 1.0, 1e-5]
        lb = zeros(5)
        ub = fill(Inf, 5)
        return Curvefit(data.stress, data.strain, func, p0, alg, true, lb, ub; extrapolate = true)
    elseif func == LinearInterpolation || func == CubicSpline || func == PCHIPInterpolation ||
                func == AkimaInterpolation
        return func(data.stress, data.strain; extrapolation = ExtrapolationType.Linear)
    elseif func == BSplineApprox
        return func(data.stress, data.strain, 3, 4, :ArcLen, :Average; extrapolation = ExtrapolationType.Linear)
    elseif func == Bilinear
        p0 = [30.0, 1000.0]
        lb = zeros(2)
        ub=  [Inf, Inf]
        return Curvefit(data.stress, data.strain, func, p0, alg, true, lb, ub; extrapolate = true)
    elseif func == SwiftVoce
        w1, w2 = 0.5, 0.5
        psw = [100, 1e-3, 0.2]
        pvc = [50, 100, 0.3]
        p0 = [w1, w2, psw..., pvc...]
        lb = [0.0, 0.0, zeros(6)...]
        ub= fill(Inf, 8)
        return Curvefit(data.stress, data.strain, func, p0, alg, true, lb, ub; extrapolate = true)
    end
    return nothing
end


function interpolant_label(interpolant, func; sigdigits = 3)
    p = zeros(10)
    try
        p = round.(interpolant.pmin; sigdigits)
    catch
        # @info "Didn't work", func
        sy = round(interpolant(0); sigdigits)
        return "σy = $sy MPa, No parameters"
    end
    sy = round(func(0, p); sigdigits)
    if func == Swift
        return "σy = $sy MPa, Swift: K = $(p[1]) MPa, ϵ0 = $(p[2]), n = $(p[3])"
    elseif func == Voce
        return "σy = $sy MPa, Voce: σ0 = $(p[1]) MPa, Rsat = $(p[2]) MPa, ζ = $(p[3])"
    elseif func == HockettSherby
        return "σy = $sy MPa, Hocket-Sherby: A = $(p[1]) MPa, B = $(p[2]) MPa, C = $(p[3]), H = $(p[4])"
    elseif func == StoughtonYoon
        return "σy = $sy MPa, Stoughton Yoon: A = $(p[1]) MPa, B = $(p[2]) MPa, C = $(p[3]), m = $(p[4]), D = $(p[5]) MPa"
    elseif func == Bilinear
        return "σy = $(p[1]) MPa, Bilinear: Etan = $(p[2]) MPa"
    elseif func == SwiftVoce
        return "σy = $sy MPa, Swift-Voce: w1 = $(p[1]), w2 = $(p[2]), K = $(p[3]) MPa, ϵ0 = $(p[4]), n = $(p[5]), σ0 = $(p[6]) MPa, Rsat = $(p[7]) MPa, ζ = $(p[8])"
    elseif func == RamberOsgoodAlternativeReparametrized
        σy, ϵy, b, r = p[1:4]
        return "σy = $σy MPa, Alternative Ramberg: ϵy = $ϵy, b = $b, r = $r"
    else
        return "This was triggered"
    end
    
end

"""
    FittedHardeningCurve{F}

Callable wrapper around an analytic hardening law `func(t, p)` and its fitted
parameter vector `pmin`, compatible with `Curvefit` evaluation and `interpolant_label`.
"""
struct FittedHardeningCurve{F}
    func::F
    pmin::Vector{Float64}
end

(f::FittedHardeningCurve)(t::Real) = f.func(t, f.pmin)
(f::FittedHardeningCurve)(t::AbstractArray) = f.func(t, f.pmin)

"""
    FittedSplineHardening{F, I}

Callable wrapper around a spline/interpolation hardening curve whose knot
values `y_knots` at evenly spaced `x_knots` were optimized against data.
"""
struct FittedSplineHardening{F, I}
    func::F
    itp::I
    x_knots::Vector{Float64}
    y_knots::Vector{Float64}
    x_last::Float64
    y_last::Float64
    end_slope::Float64
end

function FittedSplineHardening(func, itp, x_knots::Vector{Float64}, y_knots::Vector{Float64})
    x_last = last(x_knots)
    y_last = Float64(itp(x_last))
    end_slope = max(0.0, Float64(DataInterpolations.derivative(itp, x_last)))
    return FittedSplineHardening{typeof(func), typeof(itp)}(func, itp, x_knots, y_knots, x_last, y_last, end_slope)
end

function (f::FittedSplineHardening)(t::Real)
    t > f.x_last && return f.y_last + f.end_slope * (t - f.x_last)
    return f.itp(t)
end
(f::FittedSplineHardening)(t::AbstractArray) = f.(t)

function interpolant_label(interpolant::FittedSplineHardening, func; sigdigits = 3)
    sy = round(interpolant(0.0); sigdigits)
    return "σy = $sy MPa, $(nameof(func)) ($(length(interpolant.x_knots)) pts)"
end

const PARAMETRIC_HARDENING_LAWS = (
    Bilinear,
    Swift,
    Voce,
    HockettSherby,
    StoughtonYoon,
    SwiftVoce,
)

const _PARAM_SPECS = Dict{Any, Vector{NamedTuple{(:label, :lb, :ub), Tuple{String, Float64, Float64}}}}(
    Bilinear => [
        (label = "sy [MPa]", lb = 0.0, ub = Inf),
        (label = "Etan [MPa]", lb = 0.0, ub = Inf),
    ],
    Swift => [
        (label = "K [MPa]", lb = 0.0, ub = Inf),
        (label = "eps0 [-]", lb = 0.0, ub = Inf),
        (label = "n [-]", lb = 0.0, ub = Inf),
    ],
    Voce => [
        (label = "sigma0 [MPa]", lb = 0.0, ub = Inf),
        (label = "Rsat [MPa]", lb = 0.0, ub = Inf),
        (label = "zeta [-]", lb = 0.0, ub = Inf),
    ],
    HockettSherby => [
        (label = "A [MPa]", lb = 0.0, ub = Inf),
        (label = "B [MPa]", lb = 0.0, ub = Inf),
        (label = "C [-]", lb = 0.0, ub = Inf),
        (label = "H [-]", lb = 0.0, ub = Inf),
    ],
    StoughtonYoon => [
        (label = "A [MPa]", lb = 0.0, ub = Inf),
        (label = "B [MPa]", lb = 0.0, ub = Inf),
        (label = "C [-]", lb = 0.0, ub = Inf),
        (label = "m [-]", lb = 0.0, ub = Inf),
        (label = "D [MPa]", lb = 0.0, ub = Inf),
    ],
    SwiftVoce => [
        (label = "w1 [-]", lb = 0.0, ub = Inf),
        (label = "w2 [-]", lb = 0.0, ub = Inf),
        (label = "K [MPa]", lb = 0.0, ub = Inf),
        (label = "eps0 [-]", lb = 0.0, ub = Inf),
        (label = "n [-]", lb = 0.0, ub = Inf),
        (label = "sigma0 [MPa]", lb = 0.0, ub = Inf),
        (label = "Rsat [MPa]", lb = 0.0, ub = Inf),
        (label = "zeta [-]", lb = 0.0, ub = Inf),
    ],
)

"""
    hardening_param_specs(func) -> Vector{NamedTuple{(:label, :lb, :ub), Tuple{String, Float64, Float64}}}

Return parameter labels and physical bounds `(label, lb, ub)` for a parametric
hardening law `func` (or an empty vector for non-parametric laws).
"""
function hardening_param_specs(func)
    return get(_PARAM_SPECS, func, NamedTuple{(:label, :lb, :ub), Tuple{String, Float64, Float64}}[])
end

const SPLINE_HARDENING_LAWS = (
    LinearInterpolation,
    PCHIPInterpolation,
    BSplineApprox,
)

"""
    ISpline

Tag type selecting Ramsay's monotone cubic I-spline basis (`k = 3`, C² smooth)
for hardening curve fitting: `σ(ε) = σy + ∑ c_j I_j(ε)` with `σy ≥ 0, c_j ≥ 0`.
"""
struct ISpline end

function _bspline_basis(x::Real, knots::Vector{Float64}, k::Int)
    n = length(knots) - k
    B = zeros(Float64, n)
    xc = clamp(Float64(x), knots[1], knots[end])
    if xc == knots[end]
        B[end] = 1.0
        return B
    end
    for i in 1:n
        if knots[i] <= xc < knots[i + 1]
            B[i] = 1.0
        end
    end
    for d in 2:k
        B_next = zeros(Float64, length(knots) - d)
        for i in 1:length(B_next)
            den1 = knots[i + d - 1] - knots[i]
            den2 = knots[i + d] - knots[i + 1]
            t1 = den1 > 0 ? ((xc - knots[i]) / den1) * B[i] : 0.0
            t2 = den2 > 0 ? ((knots[i + d] - xc) / den2) * B[i + 1] : 0.0
            B_next[i] = t1 + t2
        end
        B = B_next
    end
    return B
end

function _ispline_basis(x::Real, breaks::Vector{Float64}; k::Int = 3)
    xmin, xmax = breaks[1], breaks[end]
    knots = vcat(fill(xmin, k + 1), breaks[2:end-1], fill(xmax, k + 1))
    B = _bspline_basis(x, knots, k + 1)
    m = length(B) - 1
    I = Vector{Float64}(undef, m)
    acc = 0.0
    for j in m:-1:1
        acc += B[j + 1]
        I[j] = acc
    end
    return I
end

function _ispline_matrix(xs::AbstractVector{<:Real}, breaks::Vector{Float64}; k::Int = 3)
    m = length(breaks) + k - 2
    Phi = Matrix{Float64}(undef, length(xs), m)
    for (r, x) in enumerate(xs)
        Phi[r, :] = _ispline_basis(x, breaks; k)
    end
    return Phi
end

"""
    FittedISplineHardening

Callable C² monotone I-spline hardening curve `σ(ε) = σy + ∑ c_j I_j(ε)`
with non-negative coefficients `c_j ≥ 0` and linear extrapolation above `x_last`.
"""
struct FittedISplineHardening
    sigma_y::Float64
    coeffs::Vector{Float64}
    breaks::Vector{Float64}
    k::Int
    x_last::Float64
    y_last::Float64
    end_slope::Float64
end

function FittedISplineHardening(sigma_y::Float64, coeffs::Vector{Float64},
                                breaks::Vector{Float64}; k::Int = 3)
    x_last = last(breaks)
    y_last = sigma_y + sum(coeffs)
    h_last = max(1e-12, x_last - breaks[end - 1])
    end_slope = max(0.0, coeffs[end] * (k / h_last))
    return FittedISplineHardening(sigma_y, coeffs, breaks, k, x_last, y_last, end_slope)
end

function (f::FittedISplineHardening)(t::Real)
    t <= f.breaks[1] && return f.sigma_y
    t > f.x_last && return f.y_last + f.end_slope * (t - f.x_last)
    return f.sigma_y + dot(f.coeffs, _ispline_basis(t, f.breaks; k = f.k))
end
(f::FittedISplineHardening)(t::AbstractArray) = f.(t)

function interpolant_label(interpolant::FittedISplineHardening, func; sigdigits = 3)
    sy = round(interpolant.sigma_y; sigdigits)
    return "σy = $sy MPa, I-Spline ($(length(interpolant.breaks)) pts)"
end

function _build_spline(func, y_knots::AbstractVector{<:Real}, x_knots::AbstractVector{<:Real})
    yk = collect(Float64, y_knots)
    xk = collect(Float64, x_knots)
    if func == BSplineApprox
        n = length(xk)
        d = min(3, n - 1)
        h = min(4, n)
        return BSplineApprox(yk, xk, d, h, :ArcLen, :Average; extrapolation = ExtrapolationType.Linear)
    else
        return func(yk, xk; extrapolation = ExtrapolationType.Linear)
    end
end

function _init_spline_knots(data, n_pts::Int, enforce_monotonicity::Bool)
    n_pts = max(3, n_pts)
    eps = Float64.(data.strain)
    sig = Float64.(data.stress)
    x_knots = collect(LinRange(0.0, maximum(eps), n_pts))
    init_itp = LinearInterpolation(sig, eps; extrapolation = ExtrapolationType.Linear)
    y_init = max.(0.0, Float64.(init_itp.(x_knots)))
    if enforce_monotonicity
        for i in 2:n_pts
            y_init[i] = max(y_init[i], y_init[i - 1] + 1e-3)
        end
    end
    return (x_knots, y_init)
end

function _unpack_spline_y(p::AbstractVector{<:Real}, enforce_monotonicity::Bool)
    if enforce_monotonicity
        y = Vector{Float64}(undef, length(p))
        y[1] = max(0.0, p[1])
        for i in 2:length(p)
            y[i] = y[i - 1] + max(0.0, p[i])
        end
        return y
    else
        return max.(0.0, Float64.(p))
    end
end

function _pack_spline_y(y_init::AbstractVector{<:Real}, enforce_monotonicity::Bool)
    if enforce_monotonicity
        p = Vector{Float64}(undef, length(y_init))
        p[1] = max(0.0, y_init[1])
        for i in 2:length(y_init)
            p[i] = max(1e-4, y_init[i] - y_init[i - 1])
        end
        return (p, zeros(length(p)))
    else
        return (collect(Float64, y_init), zeros(length(y_init)))
    end
end

function _law_initial_and_bounds(func, strain, stress)
    s0 = isempty(stress) ? 50.0 : Float64(first(stress))
    smax = isempty(stress) ? 200.0 : Float64(maximum(stress))
    if func == Bilinear
        return ([max(1.0, s0), max(10.0, smax - s0)], [0.0, 0.0])
    elseif func == Swift
        return ([max(10.0, smax), 1e-3, 0.2], [0.0, 0.0, 0.0])
    elseif func == Voce
        return ([max(1.0, s0), max(1.0, smax - s0), 5.0], [0.0, 0.0, 0.0])
    elseif func == HockettSherby
        return ([max(10.0, smax), max(1.0, smax - s0), 1.0, 0.5], [0.0, 0.0, 0.0, 0.0])
    elseif func == StoughtonYoon
        return ([max(10.0, smax), max(1.0, smax - s0), 1.0, 0.5, 1.0], zeros(5))
    elseif func == SwiftVoce
        return ([0.5, 0.5, max(10.0, smax), 1e-3, 0.2, max(1.0, s0), max(1.0, smax - s0), 5.0], zeros(8))
    end
    error("Unsupported parametric law: $func")
end

"""
    check_monotonicity(f, eps_grid; tol = -1e-6) -> (is_monotonic::Bool, min_slope::Float64)

Evaluate `f` on `eps_grid` and verify that finite-difference slopes are `>= tol`.
"""
function check_monotonicity(f, eps_grid::AbstractVector{<:Real}; tol::Float64 = -1e-6)
    length(eps_grid) < 2 && return (true, 0.0)
    vals = Float64.(f.(eps_grid))
    dvals = diff(vals)
    deps = diff(Float64.(eps_grid))
    slopes = dvals ./ max.(deps, 1e-12)
    min_slope = minimum(slopes)
    return (min_slope >= tol, min_slope)
end

"""
    count_inflections(f, eps_grid; rtol = 1e-5) -> Int

Count the number of curvature sign changes (inflection points) of `f` on `eps_grid`.
"""
function count_inflections(f, eps_grid::AbstractVector{<:Real}; rtol::Float64 = 1e-5)
    length(eps_grid) < 4 && return 0
    vals = Float64.(f.(eps_grid))
    d2 = diff(diff(vals))
    scale = max(1.0, maximum(abs, vals)) * rtol
    prev_sign = 0
    inflections = 0
    for v in d2
        abs(v) <= scale && continue
        s = v > 0 ? 1 : -1
        if prev_sign != 0 && s != prev_sign
            inflections += 1
        end
        prev_sign = s
    end
    return inflections
end

"""
    check_rate_ordering(fitters, rates, eps_grid; tol = -1e-6)

Given `fitters` and corresponding `rates`, verify that curves at higher strain
rates do not fall below curves at lower strain rates on `eps_grid`.
Returns `(is_ordered::Bool, min_gap::Float64, crossing_pairs::Vector{Tuple{Int, Int}})`.
"""
function check_rate_ordering(fitters::AbstractVector, rates::AbstractVector{<:Real},
                             eps_grid::AbstractVector{<:Real}; tol::Float64 = -1e-6)
    n = length(fitters)
    n < 2 && return (true, 0.0, Tuple{Int, Int}[])
    order = sortperm(rates)
    evals = [Float64.(fitters[idx].(eps_grid)) for idx in order]

    min_gap = Inf
    crossings = Tuple{Int, Int}[]
    for k in 1:(n - 1)
        rates[order[k + 1]] > rates[order[k]] || continue
        gap = minimum(evals[k + 1] .- evals[k])
        min_gap = min(min_gap, gap)
        if gap < tol
            push!(crossings, (order[k], order[k + 1]))
        end
    end
    isfinite(min_gap) || (min_gap = 0.0)
    return (isempty(crossings), min_gap, crossings)
end

"""
    fit_constrained_hardening(func, data; max_plastic_strain = nothing,
                              enforce_monotonicity = true, inflection_penalty = 0.0,
                              maxiter = 1500)

Fit a parametric hardening law `func` to `data` with non-negative parameter
bounds and optional monotonicity and curvature-smoothness penalties.
"""
function fit_constrained_hardening(func, data;
                                   max_plastic_strain::Union{Nothing, Real} = nothing,
                                   enforce_monotonicity::Bool = true,
                                   inflection_penalty::Float64 = 0.0,
                                   spline_num_pts::Int = 5,
                                   maxiter::Int = 1500)
    if func == ISpline
        eps = Float64.(data.strain)
        sig = Float64.(data.stress)
        n_pts = max(3, spline_num_pts)
        breaks = collect(LinRange(0.0, maximum(eps), n_pts))
        Phi_data = _ispline_matrix(eps, breaks; k = 3)
        m = size(Phi_data, 2)

        emax = isnothing(max_plastic_strain) ? maximum(eps) : max(maximum(eps), Float64(max_plastic_strain))
        eval_grid = collect(LinRange(0.0, emax, 60))
        Phi_grid = _ispline_matrix(eval_grid, breaks; k = 3)

        sy0 = max(0.0, Float64(first(sig)))
        span = max(1.0, Float64(maximum(sig)) - sy0)
        p0 = vcat(sy0, fill(span / m, m))
        lb = zeros(m + 1)

        function ispline_objective(p)
            any(p .< lb) && return 1e18 + sum(abs2, min.(0.0, p .- lb)) * 1e12
            sy = p[1]
            c = view(p, 2:(m + 1))
            pred_data = sy .+ Phi_data * c
            loss = sum(abs2, pred_data .- sig) / length(eps)
            if inflection_penalty > 0.0
                pred_grid = sy .+ Phi_grid * c
                loss += inflection_penalty * sum(abs2, diff(diff(pred_grid)))
            end
            return loss
        end

        res = Optim.optimize(ispline_objective, p0, NelderMead(), Optim.Options(iterations = maxiter))
        p_opt = max.(Optim.minimizer(res), lb)
        return FittedISplineHardening(p_opt[1], collect(Float64, p_opt[2:end]), breaks; k = 3)
    elseif func in SPLINE_HARDENING_LAWS
        eps = Float64.(data.strain)
        sig = Float64.(data.stress)
        x_knots, y_init = _init_spline_knots(data, spline_num_pts, enforce_monotonicity)
        p0, lb = _pack_spline_y(y_init, enforce_monotonicity)
        emax = isnothing(max_plastic_strain) ? maximum(eps) : max(maximum(eps), Float64(max_plastic_strain))
        eval_grid = collect(LinRange(0.0, emax, 60))

        function spline_objective(p)
            any(p .< lb) && return 1e18 + sum(abs2, min.(0.0, p .- lb)) * 1e12
            yk = _unpack_spline_y(p, enforce_monotonicity)
            itp = _build_spline(func, yk, x_knots)
            pred_data = itp.(eps)
            loss = sum(abs2, pred_data .- sig) / length(eps)

            if enforce_monotonicity || inflection_penalty > 0.0
                pred_grid = itp.(eval_grid)
                if enforce_monotonicity
                    loss += 1e6 * sum(abs2, max.(0.0, -diff(pred_grid)))
                end
                if inflection_penalty > 0.0
                    loss += inflection_penalty * sum(abs2, diff(diff(pred_grid)))
                end
            end
            return loss
        end

        res = Optim.optimize(spline_objective, p0, NelderMead(), Optim.Options(iterations = maxiter))
        p_opt = max.(Optim.minimizer(res), lb)
        y_opt = _unpack_spline_y(p_opt, enforce_monotonicity)
        itp_opt = _build_spline(func, y_opt, x_knots)
        return FittedSplineHardening(func, itp_opt, x_knots, y_opt)
    elseif !(func in PARAMETRIC_HARDENING_LAWS)
        return make_interpolant(func, data)
    end

    eps = Float64.(data.strain)
    sig = Float64.(data.stress)
    p0, lb = _law_initial_and_bounds(func, eps, sig)

    # Warm-start from unconstrained Curvefit when possible
    try
        base_fit = make_interpolant(func, data)
        if hasproperty(base_fit, :pmin)
            p0 = max.(Float64.(base_fit.pmin), lb .+ 1e-8)
        end
    catch
    end

    emax = isnothing(max_plastic_strain) ? maximum(eps) : max(maximum(eps), Float64(max_plastic_strain))
    eval_grid = collect(LinRange(0.0, emax, 60))

    function objective(p)
        any(p .< lb) && return 1e18 + sum(abs2, min.(0.0, p .- lb)) * 1e12
        pred_data = func(eps, p)
        loss = sum(abs2, pred_data .- sig) / length(eps)

        if enforce_monotonicity || inflection_penalty > 0.0
            pred_grid = func(eval_grid, p)
            if enforce_monotonicity
                neg_slopes = max.(0.0, -diff(pred_grid))
                loss += 1e6 * sum(abs2, neg_slopes)
            end
            if inflection_penalty > 0.0
                d2 = diff(diff(pred_grid))
                loss += inflection_penalty * sum(abs2, d2)
            end
        end
        return loss
    end

    res = Optim.optimize(objective, p0, NelderMead(), Optim.Options(iterations = maxiter))
    p_opt = max.(Optim.minimizer(res), lb)
    return FittedHardeningCurve(func, p_opt)
end

"""
    fit_multirate_curves(funcs, datas, rates; max_plastic_strain = nothing,
                         enforce_monotonicity = true, enforce_non_crossing = true,
                         inflection_penalty = 0.0, min_rate_gap = 1e-3, maxiter = 2500)

Jointly fit multiple parametric hardening curves across strain rates `rates`,
enforcing monotonicity, smoothness, and non-crossing (`σ(ε, rate_high) >= σ(ε, rate_low)`).
Returns a vector of `FittedHardeningCurve`s in the original input order.
"""
function fit_multirate_curves(funcs::AbstractVector, datas::AbstractVector, rates::AbstractVector{<:Real};
                              max_plastic_strain::Union{Nothing, Real} = nothing,
                              enforce_monotonicity::Bool = true,
                              enforce_non_crossing::Bool = true,
                              inflection_penalty::Float64 = 0.0,
                              spline_num_pts::AbstractVector{Int} = fill(5, length(datas)),
                              min_rate_gap::Float64 = 1e-3,
                              maxiter::Int = 2500)
    n = length(datas)
    @assert n == length(funcs) == length(rates) == length(spline_num_pts)

    is_supported = f -> (f in PARAMETRIC_HARDENING_LAWS) || (f in SPLINE_HARDENING_LAWS) || (f == ISpline)
    if any(!is_supported, funcs)
        return [fit_constrained_hardening(funcs[i], datas[i];
                                           max_plastic_strain,
                                           enforce_monotonicity,
                                           inflection_penalty,
                                           spline_num_pts = spline_num_pts[i]) for i in 1:n]
    end

    order = sortperm(rates)
    p0_blocks = Vector{Vector{Float64}}(undef, n)
    lb_blocks = Vector{Vector{Float64}}(undef, n)
    x_knots_list = Vector{Vector{Float64}}(undef, n)
    phi_data_list = Vector{Matrix{Float64}}(undef, n)
    phi_grid_list = Vector{Matrix{Float64}}(undef, n)
    offsets = Vector{Int}(undef, n)
    total_params = 0

    emax = isnothing(max_plastic_strain) ? maximum(d -> maximum(d.strain), datas) : Float64(max_plastic_strain)
    eval_grid = collect(LinRange(0.0, emax, 50))

    for i in 1:n
        single = fit_constrained_hardening(funcs[i], datas[i];
                                           max_plastic_strain,
                                           enforce_monotonicity,
                                           inflection_penalty,
                                           spline_num_pts = spline_num_pts[i])
        if funcs[i] == ISpline
            x_knots_list[i] = single.breaks
            phi_data_list[i] = _ispline_matrix(datas[i].strain, single.breaks; k = 3)
            phi_grid_list[i] = _ispline_matrix(eval_grid, single.breaks; k = 3)
            p0_i = vcat(single.sigma_y, single.coeffs)
            lb = zeros(length(p0_i))
            p0_blocks[i] = max.(p0_i, 1e-8)
            lb_blocks[i] = lb
        elseif funcs[i] in SPLINE_HARDENING_LAWS
            x_knots_list[i] = single.x_knots
            phi_data_list[i] = Matrix{Float64}(undef, 0, 0)
            phi_grid_list[i] = Matrix{Float64}(undef, 0, 0)
            p0_i, lb = _pack_spline_y(single.y_knots, enforce_monotonicity)
            p0_blocks[i] = p0_i
            lb_blocks[i] = lb
        else
            x_knots_list[i] = Float64[]
            phi_data_list[i] = Matrix{Float64}(undef, 0, 0)
            phi_grid_list[i] = Matrix{Float64}(undef, 0, 0)
            _, lb = _law_initial_and_bounds(funcs[i], datas[i].strain, datas[i].stress)
            p0_blocks[i] = max.(Float64.(single.pmin), lb .+ 1e-8)
            lb_blocks[i] = lb
        end
        offsets[i] = total_params
        total_params += length(lb)
    end

    p0 = reduce(vcat, p0_blocks)
    lb_all = reduce(vcat, lb_blocks)

    function joint_objective(p)
        any(p .< lb_all) && return 1e18 + sum(abs2, min.(0.0, p .- lb_all)) * 1e12

        loss = 0.0
        grid_evals = Vector{Vector{Float64}}(undef, n)

        for i in 1:n
            len = length(lb_blocks[i])
            pi = view(p, (offsets[i] + 1):(offsets[i] + len))
            eps_i = datas[i].strain
            sig_i = datas[i].stress

            if funcs[i] == ISpline
                sy = pi[1]
                c = view(pi, 2:len)
                pred_i = sy .+ phi_data_list[i] * c
                ge = sy .+ phi_grid_list[i] * c
            elseif funcs[i] in SPLINE_HARDENING_LAWS
                yk = _unpack_spline_y(pi, enforce_monotonicity)
                itp = _build_spline(funcs[i], yk, x_knots_list[i])
                pred_i = itp.(eps_i)
                ge = Float64.(itp.(eval_grid))
            else
                pred_i = funcs[i](eps_i, pi)
                ge = Float64.(funcs[i](eval_grid, pi))
            end

            loss += sum(abs2, pred_i .- sig_i) / length(eps_i)
            grid_evals[i] = ge

            if enforce_monotonicity && funcs[i] != ISpline
                loss += 1e6 * sum(abs2, max.(0.0, -diff(ge)))
            end
            if inflection_penalty > 0.0
                loss += inflection_penalty * sum(abs2, diff(diff(ge)))
            end
        end

        if enforce_non_crossing && n >= 2
            for k in 1:(n - 1)
                idx_lo, idx_hi = order[k], order[k + 1]
                rates[idx_hi] > rates[idx_lo] || continue
                violation = max.(0.0, grid_evals[idx_lo] .- grid_evals[idx_hi] .+ min_rate_gap)
                loss += 1e6 * sum(abs2, violation)
            end
        end

        return loss
    end

    res = Optim.optimize(joint_objective, p0, NelderMead(), Optim.Options(iterations = maxiter))
    p_opt = max.(Optim.minimizer(res), lb_all)

    results = Vector{Any}([begin
        len = length(lb_blocks[i])
        pi = collect(Float64, view(p_opt, (offsets[i] + 1):(offsets[i] + len)))
        if funcs[i] == ISpline
            FittedISplineHardening(pi[1], pi[2:end], x_knots_list[i]; k = 3)
        elseif funcs[i] in SPLINE_HARDENING_LAWS
            yk = _unpack_spline_y(pi, enforce_monotonicity)
            itp = _build_spline(funcs[i], yk, x_knots_list[i])
            FittedSplineHardening(funcs[i], itp, x_knots_list[i], yk)
        else
            FittedHardeningCurve(funcs[i], pi)
        end
    end for i in 1:n])

    if enforce_non_crossing && n >= 2
        _adjust_noncrossing_downward!(results, order, rates, emax, min_rate_gap, enforce_monotonicity)
    end

    return results
end

function _max_noncrossing_slope(y_last::Float64, x_last::Float64, f_hi, emax::Float64, min_rate_gap::Float64)
    emax <= x_last && return Inf
    s_max = Inf
    for t in LinRange(x_last, emax, 100)
        t <= x_last && continue
        allowed = (Float64(f_hi(t)) - min_rate_gap - y_last) / (t - x_last)
        s_max = min(s_max, allowed)
    end
    return max(0.0, s_max)
end

function _adjust_noncrossing_downward!(results::Vector, order::Vector{Int}, rates::AbstractVector{<:Real},
                                       emax::Float64, min_rate_gap::Float64, enforce_monotonicity::Bool)
    n = length(results)
    for k in (n - 1):-1:1
        idx_lo, idx_hi = order[k], order[k + 1]
        rates[idx_hi] > rates[idx_lo] || continue
        f_lo = results[idx_lo]
        f_hi = results[idx_hi]

        if f_lo isa FittedSplineHardening
            yk = copy(f_lo.y_knots)
            changed_knots = false
            for j in eachindex(yk)
                cap = Float64(f_hi(f_lo.x_knots[j])) - min_rate_gap
                if yk[j] > cap
                    yk[j] = cap
                    changed_knots = true
                end
            end
            if changed_knots
                if enforce_monotonicity
                    for j in 2:length(yk)
                        yk[j] = max(yk[j], yk[j - 1])
                    end
                end
                itp = _build_spline(f_lo.func, yk, f_lo.x_knots)
                f_lo = FittedSplineHardening(f_lo.func, itp, f_lo.x_knots, yk)
            end
            s_max = _max_noncrossing_slope(f_lo.y_last, f_lo.x_last, f_hi, emax, min_rate_gap)
            if f_lo.end_slope > s_max
                f_lo = FittedSplineHardening(f_lo.func, f_lo.itp, f_lo.x_knots, f_lo.y_knots,
                                             f_lo.x_last, f_lo.y_last, s_max)
            end
            results[idx_lo] = f_lo
        elseif f_lo isa FittedISplineHardening
            s_max = _max_noncrossing_slope(f_lo.y_last, f_lo.x_last, f_hi, emax, min_rate_gap)
            if f_lo.end_slope > s_max
                results[idx_lo] = FittedISplineHardening(f_lo.sigma_y, f_lo.coeffs, f_lo.breaks, f_lo.k,
                                                        f_lo.x_last, f_lo.y_last, s_max)
            end
        end
    end
    return results
end
