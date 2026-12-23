"""
Pure piecewise cubic Bézier geometry and inline ImPlot interactive editor.
"""

function cubic_bezier_point(t::Real, P0, P1, P2, P3)
    a = 1.0 - t
    b = a * a
    c = b * a
    w0 = c
    w1 = 3.0 * b * t
    w2 = 3.0 * a * t * t
    w3 = t * t * t
    return SVector{2, Float64}(
        w0 * P0[1] + w1 * P1[1] + w2 * P2[1] + w3 * P3[1],
        w0 * P0[2] + w1 * P1[2] + w2 * P2[2] + w3 * P3[2],
    )
end

function piecewise_cubic_bezier(control_points::Vector{SVector{2, Float64}}; N_segments::Int = 50)
    curve_points = SVector{2, Float64}[]
    n_points = length(control_points)
    n_points < 4 && return curve_points

    num_segments = div(n_points - 1, 3)
    ti = (0:N_segments) .* (1.0 / N_segments)
    for k in 0:(num_segments - 1)
        idx = 3 * k + 1
        P0, P1, P2, P3 = control_points[idx], control_points[idx + 1],
                         control_points[idx + 2], control_points[idx + 3]
        for i in 0:N_segments
            push!(curve_points, cubic_bezier_point(ti[i + 1], P0, P1, P2, P3))
        end
    end
    return curve_points
end

function is_main_vertex(vertices, idx::Int)
    @assert firstindex(vertices) <= idx <= lastindex(vertices)
    return mod(idx, 3) == 1
end

function move_control_vertices!(vertices::Vector{SVector{2, Float64}}, idx::Int, new_pos::SVector{2, Float64})
    old_pos = vertices[idx]
    vertices[idx] = new_pos

    if is_main_vertex(vertices, idx)
        attached = if idx == firstindex(vertices)
            (idx + 1,)
        elseif idx == lastindex(vertices)
            (idx - 1,)
        else
            (idx - 1, idx + 1)
        end
        dmove = new_pos - old_pos
        for i in attached
            vertices[i] = vertices[i] + dmove
        end
        return nothing
    end

    if idx - 1 == firstindex(vertices) || idx + 1 == lastindex(vertices)
        return nothing
    end

    if is_main_vertex(vertices, idx - 1)
        center = vertices[idx - 1]
        V = vertices[idx - 2]
        idnext = idx - 2
    else
        center = vertices[idx + 1]
        V = vertices[idx + 2]
        idnext = idx + 2
    end
    L = norm(V - center)
    dir = center - vertices[idx]
    nd = norm(dir)
    if nd > 0
        vertices[idnext] = (dir / nd) * L + center
    end
    return nothing
end

function find_closest_main_segment_horizontal(vertices::Vector{SVector{2, Float64}}, P::SVector{2, Float64})
    segments = div(length(vertices) - 1, 3)
    x = P[1]
    for k in 0:(segments - 1)
        idx = 3 * k + 1
        i1, i2 = idx, idx + 3
        V1, V2 = vertices[i1], vertices[i2]
        x1, x2 = V1[1], V2[1]
        if k == 0 && x <= x1
            return (0.5 * V1 + 0.5 * V2, i1, i2)
        elseif k == segments - 1 && x >= x2
            return (0.5 * V1 + 0.5 * V2, i1, i2)
        elseif x1 <= x <= x2
            t = x2 ≈ x1 ? 0.5 : (x - x1) / (x2 - x1)
            return ((1.0 - t) * V1 + t * V2, i1, i2)
        end
    end
    return (0.5 * vertices[1] + 0.5 * vertices[4], 1, 4)
end

function add_bezier_segment!(vertices::Vector{SVector{2, Float64}}, mousepos::SVector{2, Float64})
    _, i1, i2 = find_closest_main_segment_horizontal(vertices, mousepos)
    V1, V2 = vertices[i1 + 1], vertices[i2 - 1]
    C1 = 0.75 * V1 + 0.25 * V2
    C2 = 0.50 * V1 + 0.50 * V2
    C3 = 0.25 * V1 + 0.75 * V2
    insert_idx = i1 + 2
    splice!(vertices, insert_idx:(insert_idx - 1), [C1, C2, C3])
    return nothing
end

function remove_bezier_segment!(vertices::Vector{SVector{2, Float64}}, mousepos::SVector{2, Float64})
    length(vertices) <= 4 && return nothing
    _, i1, i2 = find_closest_main_segment_horizontal(vertices, mousepos)
    deleteat!(vertices, (i1, i1 + 1, i2 - 1))
    return nothing
end

"""
    init_bezier_state(ds::CurveDataset) -> BezierEditState

Initialize a `BezierEditState` in normalized `[0, 1]` coordinates for `ds`.
"""
function init_bezier_state(ds::CurveDataset)
    max_s = max(maximum(ds.base_strain), 1e-12)
    max_y = max(maximum(ds.base_stress), 1e-12)
    sn = ds.base_strain ./ max_s
    yn = ds.base_stress ./ max_y

    P1 = SVector{2, Float64}(0.0, 0.0)
    P4 = SVector{2, Float64}(last(sn), last(yn))
    mp2 = something(findfirst(x -> x > 0.2, sn), clamp(div(length(sn), 4), 1, length(sn)))
    mp3 = something(findfirst(x -> x > 0.8, sn), clamp(div(3 * length(sn), 4), 1, length(sn)))
    P2 = SVector{2, Float64}(sn[mp2], min(1.0, 1.4 * yn[mp2]))
    P3 = SVector{2, Float64}(sn[mp3], min(1.0, 1.4 * yn[mp3]))

    return BezierEditState(;
        dataset_id = ds.id,
        control_points = SVector{2, Float64}[P1, P2, P3, P4],
        scale_strain = max_s,
        scale_stress = max_y,
    )
end

"""
    apply_bezier_to_dataset!(ds::CurveDataset, bs::BezierEditState)

Evaluate the piecewise cubic Bézier curve and write it into `ds.base_strain` / `ds.base_stress`.
"""
function apply_bezier_to_dataset!(ds::CurveDataset, bs::BezierEditState)
    curve = piecewise_cubic_bezier(bs.control_points)
    isempty(curve) && return nothing
    ds.base_strain = [p[1] * bs.scale_strain for p in curve]
    ds.base_stress = [p[2] * bs.scale_stress for p in curve]
    ds.dirty_true_stress = true
    return nothing
end

"""
    render_bezier_overlay!(state::AppState, ds::CurveDataset)

Render interactive Bézier control polygon, curve, and `ImPlot.DragPoint` handles
directly on the active ImPlot canvas.
"""
function render_bezier_overlay!(state::AppState, ds::CurveDataset)
    bs = state.bezier_state
    (bs === nothing || bs.dataset_id != ds.id) && return nothing

    pts = bs.control_points
    sx, sy = bs.scale_strain, bs.scale_stress

    # Control polygon
    cx = [p[1] * sx for p in pts]
    cy = [p[2] * sy for p in pts]
    poly_spec = ImPlot.ImPlotSpec(;
        LineColor = CImGui.ImVec4(0.5f0, 0.5f0, 0.5f0, 0.6f0),
        LineWeight = 1.0f0,
    )
    ImPlot.PlotLine("Bézier Polygon", cx, cy; spec = poly_spec)

    # Evaluated Bézier curve
    curve = piecewise_cubic_bezier(pts)
    if !isempty(curve)
        bx = [p[1] * sx for p in curve]
        by = [p[2] * sy for p in curve]
        curve_spec = ImPlot.ImPlotSpec(;
            LineColor = CImGui.ImVec4(0.95f0, 0.45f0, 0.05f0, 1.0f0),
            LineWeight = 3.0f0,
        )
        ImPlot.PlotLine("Bézier Preview", bx, by; spec = curve_spec)
    end

    # Interactive control points
    for i in eachindex(pts)
        px_ref = Ref{Cdouble}(pts[i][1] * sx)
        py_ref = Ref{Cdouble}(pts[i][2] * sy)
        col = is_main_vertex(pts, i) ? CImGui.ImVec4(0.9f0, 0.1f0, 0.1f0, 1.0f0) :
                                       CImGui.ImVec4(0.3f0, 0.3f0, 0.3f0, 1.0f0)
        if ImPlot.DragPoint(100 + i, px_ref, py_ref, col, 6.0f0)
            new_pos = SVector{2, Float64}(px_ref[] / sx, py_ref[] / sy)
            move_control_vertices!(pts, i, new_pos)
        end
    end

    # Keyboard shortcuts when plot is hovered: 'a' adds segment, 'd' deletes segment
    if ImPlot.IsPlotHovered()
        mpos = ImPlot.GetPlotMousePos()
        norm_mpos = SVector{2, Float64}(mpos.x / sx, mpos.y / sy)
        if CImGui.IsKeyPressed(CImGui.ImGuiKey_A)
            add_bezier_segment!(pts, norm_mpos)
        elseif CImGui.IsKeyPressed(CImGui.ImGuiKey_D)
            remove_bezier_segment!(pts, norm_mpos)
        end
    end

    return nothing
end
