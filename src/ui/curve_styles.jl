"""
    CurveSubtypeStyle

Visual styling specification for a curve subtype within a `CurveDataset` family,
derived from the dataset's accent color.
"""
Base.@kwdef struct CurveSubtypeStyle
    hue_shift::Float32 = 0.0f0
    lightness_shift::Float32 = 0.0f0
    saturation_scale::Float32 = 1.0f0
    alpha::Float32 = 1.0f0
    width::Float32 = 1.5f0
    style::Symbol = :solid          # :solid, :dashed, :dotted, :scatter
    dash_px::Float32 = 8.0f0
    gap_px::Float32 = 5.0f0
    marker::Cint = Cint(0)
    marker_size::Float32 = 3.5f0
end

# Central styling table for all curve subtypes of a dataset family.
# Edit colors (hue/lightness/saturation/alpha), line widths, and line styles here.
const CURVE_FAMILY_STYLES = Dict{Symbol, CurveSubtypeStyle}(
    :raw => CurveSubtypeStyle(
        hue_shift = -12.0f0,
        lightness_shift = 0.18f0,
        saturation_scale = 0.55f0,
        alpha = 0.45f0,
        width = 1.0f0,
        style = :solid,
    ),
    :engineering => CurveSubtypeStyle(
        hue_shift = 12.0f0,
        lightness_shift = 0.08f0,
        saturation_scale = 0.75f0,
        alpha = 0.65f0,
        width = 1.2f0,
        style = :solid,
    ),
    :true_stress => CurveSubtypeStyle(
        hue_shift = 0.0f0,
        lightness_shift = 0.0f0,
        saturation_scale = 1.0f0,
        alpha = 0.90f0,
        width = 1.5f0,
        style = :solid,
    ),
    :hardening_points => CurveSubtypeStyle(
        hue_shift = -16.0f0,
        lightness_shift = -0.10f0,
        saturation_scale = 1.0f0,
        alpha = 0.90f0,
        width = 1.0f0,
        style = :scatter,
        marker = Cint(ImPlot.ImPlotMarker_Cross),
        marker_size = 3.5f0,
    ),
    :hardening_fit => CurveSubtypeStyle(
        hue_shift = 0.0f0,
        lightness_shift = -0.12f0,
        saturation_scale = 1.10f0,
        alpha = 1.0f0,
        width = 2.4f0,
        style = :solid,
    ),
    :true_stress_fit => CurveSubtypeStyle(
        hue_shift = 16.0f0,
        lightness_shift = -0.04f0,
        saturation_scale = 1.05f0,
        alpha = 0.95f0,
        width = 2.0f0,
        style = :solid,
    ),
    :modulus_line => CurveSubtypeStyle(
        hue_shift = -10.0f0,
        lightness_shift = -0.08f0,
        saturation_scale = 0.95f0,
        alpha = 0.85f0,
        width = 1.5f0,
        style = :dashed,
        dash_px = 8.0f0,
        gap_px = 5.0f0,
    ),
    :offset_line => CurveSubtypeStyle(
        hue_shift = 10.0f0,
        lightness_shift = 0.06f0,
        saturation_scale = 0.80f0,
        alpha = 0.65f0,
        width = 1.1f0,
        style = :dotted,
        dash_px = 3.5f0,
        gap_px = 4.0f0,
    ),
)

function _rgb_to_hsl(r::Real, g::Real, b::Real)
    rf, gf, bf = Float64(r), Float64(g), Float64(b)
    cmax = max(rf, gf, bf)
    cmin = min(rf, gf, bf)
    delta = cmax - cmin
    l = 0.5 * (cmax + cmin)

    if delta <= 1e-12
        return (0.0, 0.0, l)
    end

    s = l > 0.5 ? delta / (2.0 - cmax - cmin) : delta / (cmax + cmin)
    h = if cmax == rf
        60.0 * mod((gf - bf) / delta, 6.0)
    elseif cmax == gf
        60.0 * ((bf - rf) / delta + 2.0)
    else
        60.0 * ((rf - gf) / delta + 4.0)
    end
    return (mod(h, 360.0), clamp(s, 0.0, 1.0), clamp(l, 0.0, 1.0))
end

function _hue_to_rgb(p::Float64, q::Float64, t::Float64)
    tt = mod(t, 1.0)
    tt < 1 / 6 && return p + (q - p) * 6.0 * tt
    tt < 0.5   && return q
    tt < 2 / 3 && return p + (q - p) * (2 / 3 - tt) * 6.0
    return p
end

function _hsl_to_rgb(h::Real, s::Real, l::Real)
    sf = clamp(Float64(s), 0.0, 1.0)
    lf = clamp(Float64(l), 0.0, 1.0)
    if sf <= 1e-12
        return (lf, lf, lf)
    end
    q = lf < 0.5 ? lf * (1.0 + sf) : lf + sf - lf * sf
    p = 2.0 * lf - q
    hk = mod(Float64(h), 360.0) / 360.0
    r = _hue_to_rgb(p, q, hk + 1 / 3)
    g = _hue_to_rgb(p, q, hk)
    b = _hue_to_rgb(p, q, hk - 1 / 3)
    return (clamp(r, 0.0, 1.0), clamp(g, 0.0, 1.0), clamp(b, 0.0, 1.0))
end

"""
    derive_accent_color(accent; hue_shift = 0.0, lightness_shift = 0.0,
                        saturation_scale = 1.0, alpha = accent[4]) -> CImGui.ImVec4

Derive a color close to `accent` by shifting HSL hue (degrees), shifting
lightness (`[-1, 1]`), scaling saturation, and setting opacity `alpha`.
"""
function derive_accent_color(accent::NTuple{4, Float32};
                             hue_shift::Real = 0.0,
                             lightness_shift::Real = 0.0,
                             saturation_scale::Real = 1.0,
                             alpha::Real = accent[4])
    h, s, l = _rgb_to_hsl(accent[1], accent[2], accent[3])
    h_new = mod(h + Float64(hue_shift), 360.0)
    s_new = clamp(s * Float64(saturation_scale), 0.0, 1.0)
    l_new = clamp(l + Float64(lightness_shift), 0.0, 1.0)
    r, g, b = _hsl_to_rgb(h_new, s_new, l_new)
    return CImGui.ImVec4(Float32(r), Float32(g), Float32(b), Float32(clamp(alpha, 0.0, 1.0)))
end

"""
    curve_style(subtype::Symbol) -> CurveSubtypeStyle

Look up the `CurveSubtypeStyle` for `subtype` in `CURVE_FAMILY_STYLES`.
"""
function curve_style(subtype::Symbol)
    return get(CURVE_FAMILY_STYLES, subtype, CurveSubtypeStyle())
end

"""
    curve_color(accent::NTuple{4, Float32}, subtype::Symbol) -> CImGui.ImVec4

Compute the derived color for `subtype` from the dataset's `accent` color.
"""
function curve_color(accent::NTuple{4, Float32}, subtype::Symbol)
    st = curve_style(subtype)
    return derive_accent_color(accent;
                               hue_shift = st.hue_shift,
                               lightness_shift = st.lightness_shift,
                               saturation_scale = st.saturation_scale,
                               alpha = st.alpha)
end

"""
    curve_implot_spec(accent::NTuple{4, Float32}, subtype::Symbol) -> ImPlot.ImPlotSpec

Build an `ImPlotSpec` for `subtype` using the dataset's `accent` color.
"""
function curve_implot_spec(accent::NTuple{4, Float32}, subtype::Symbol)
    st = curve_style(subtype)
    col = curve_color(accent, subtype)
    if st.style == :scatter
        return ImPlot.ImPlotSpec(;
            Marker = st.marker,
            MarkerSize = st.marker_size,
            MarkerLineColor = col,
            LineColor = col,
            LineWeight = st.width,
        )
    else
        return ImPlot.ImPlotSpec(;
            LineColor = col,
            LineWeight = st.width,
        )
    end
end
