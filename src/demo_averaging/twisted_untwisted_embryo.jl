using ShroffCelegansModels
using ShroffCelegansModels.Makie
using ShroffCelegansModels.GeometryBasics
using LinearAlgebra: norm

# Side-by-side twisted / untwisted (straightened) view of ONE embryo.
#
#   left  : the embryo as imaged — the spline model at the chosen timepoint,
#           with the lattice seam cells and the annotations at their raw
#           (twisted) positions.
#   right : the same timepoint after `untwist_annotations` — the straightened
#           model and the annotations at their untwisted coordinates
#           (x = LR, y = DV, z = AP).
#
# Both views use the SAME fixed camera and the SAME labels/colours, so the
# left/right (R/L) side of a cell can be compared directly between the two
# frames and between timepoints. Seam cells are labelled R / L (spline 1 and
# spline 17 respectively) and coloured consistently (R = orange, L = blue).
# The camera is only changed by the "View" menu or "Reset camera"; moving the
# timepoint slider never re-orients it.

const TWISTED_UNTWISTED_R_COLOR = RGBf(0.95, 0.55, 0.10)
const TWISTED_UNTWISTED_L_COLOR = RGBf(0.20, 0.45, 0.90)

# Distance (voxels) from `p` to the continuous transverse spline `k`.
function _min_dist_to_transverse_spline(model, k::Integer, p; n = 801)
    s = ShroffCelegansModels.transverse_spline(model, k)
    return minimum(norm(s(t) - p) for t in range(0.0, 1.0; length = n))
end

# Camera presets in display coordinates (display = swapyz_scale: x = LR,
# y = AP, z = DV). Up is always +z (DV).
const TWISTED_UNTWISTED_VIEWS = Dict(
    "Along +AP, DV up" => Vec3f(0, -1, 0.25),
    "Along -AP, DV up" => Vec3f(0, 1, 0.25),
    "Side (from -LR), DV up" => Vec3f(-1, 0, 0.25),
    "Side (from +LR), DV up" => Vec3f(1, 0, 0.25),
    "Top (DV axis)" => Vec3f(0, -0.02, 1),
)

function _set_fixed_camera!(lscene, center::Point3f, extent::Real, dir::Vec3f)
    cam3d!(lscene.scene)
    eye = center + Point3f(normalize(dir) * 2.2f0 * Float32(extent))
    upvec = abs(dir[3]) > 0.9 ? Vec3f(0, 1, 0) : Vec3f(0, 0, 1)
    update_cam!(lscene.scene, eye, center, upvec)
end

function twisted_untwisted_embryo(
    dataset::ShroffCelegansModels.Datasets.NormalizedDataset;
    initial_timepoint::Integer = 0,
    initial_annotation::Union{AbstractString, Nothing} = nothing,
    state_listener::Union{Function, Nothing} = nothing,
)
    cell_key_range = range(dataset.cell_key)
    mapping = dataset.cell_key.mapping
    display_names = sort!(collect(String.(values(mapping))))
    raw_for_display = Dict(String(v) => String(k) for (k, v) in mapping)
    isempty(display_names) && error("dataset $(dataset.path) has no named annotations")

    mts = ShroffCelegansModels.ModelTimeSeries(dataset; max_cache_size = 8)

    f = Figure(size = (1900, 1000))
    Label(f[0, 1:2], dataset.path; tellwidth = false)
    twisted_title = Observable("Twisted")
    untwisted_title = Observable("Untwisted (straightened)")
    lt = LScene(f[1, 1]; show_axis = false)
    lu = LScene(f[1, 2]; show_axis = false)
    Label(f[1, 1, Top()], twisted_title; tellwidth = false)
    Label(f[1, 2, Top()], untwisted_title; tellwidth = false)

    # ---- controls ----------------------------------------------------------
    start_tp = initial_timepoint in cell_key_range ? initial_timepoint : first(cell_key_range)
    sg = SliderGrid(f[2, 1:2],
        (label = "Timepoint", range = cell_key_range, startvalue = start_tp),
    )
    tp_slider = sg.sliders[1]

    start_name = something(initial_annotation, "RIBL" in display_names ? "RIBL" : first(display_names))
    start_name in display_names || (start_name = first(display_names))
    ctl = GridLayout(f[3, 1:2]; tellwidth = false)
    Label(ctl[1, 1], "Cell"; halign = :right)
    cell_menu = Menu(ctl[1, 2]; options = display_names, default = start_name, width = 140)
    Label(ctl[1, 3], "View"; halign = :right)
    view_names = sort!(collect(keys(TWISTED_UNTWISTED_VIEWS)))
    view_menu = Menu(ctl[1, 4]; options = view_names, default = "Along +AP, DV up", width = 200)
    Label(ctl[1, 5], "Mesh"; halign = :right)
    mesh_toggle = Toggle(ctl[1, 6]; active = true)
    Label(ctl[1, 7], "All labels"; halign = :right)
    labels_toggle = Toggle(ctl[1, 8]; active = false)
    Label(ctl[1, 9], "Central spline"; halign = :right)
    central_toggle = Toggle(ctl[1, 10]; active = true)
    reset_button = Button(ctl[1, 11]; label = "Reset camera")
    trace_button = Button(ctl[1, 12]; label = "Plot LR trace")

    info_text = Observable("")
    Label(f[4, 1:2], info_text; tellwidth = false, justification = :left, fontsize = 15)

    ax_trace = Axis(f[5, 1:2];
        xlabel = "Timepoint", ylabel = "Untwisted x (µm); + = R side, − = L side",
        title = "LR coordinate of the selected cell (press \"Plot LR trace\")",
        height = 160)
    hlines!(ax_trace, [0.0]; color = :gray)
    trace_pts = Observable(Point2f[])
    scatterlines!(ax_trace, trace_pts; color = :black, markersize = 6)
    tp_marker = Observable(Float32(start_tp))
    vlines!(ax_trace, tp_marker; color = :red)

    # ---- scene observables -------------------------------------------------
    empty_mesh = GeometryBasics.Mesh(Point3f[Point3f(0), Point3f(1, 0, 0), Point3f(0, 1, 0)],
                                     [GeometryBasics.TriangleFace(1, 2, 3)])
    tmesh = Observable{Any}(empty_mesh)
    umesh = Observable{Any}(empty_mesh)
    t_seam = Observable(Point3f[]);  u_seam = Observable(Point3f[])
    t_seam_lab = Observable(Point3f[]);  u_seam_lab = Observable(Point3f[])
    seam_text = Observable(String[])
    seam_color = Observable(RGBf[])
    t_cs = Observable(Point3f[]);  u_cs = Observable(Point3f[])
    t_cells = Observable(Point3f[]);  u_cells = Observable(Point3f[])
    cell_text = Observable(String[])
    t_sel = Observable(Point3f[]);  u_sel = Observable(Point3f[])
    t_sel_cp = Observable(Point3f[])   # nearest central point of the selected cell
    sel_line = Observable(Point3f[])

    for (ls, mesh, seam, lab, cs, cells, sel) in (
            (lt, tmesh, t_seam, t_seam_lab, t_cs, t_cells, t_sel),
            (lu, umesh, u_seam, u_seam_lab, u_cs, u_cells, u_sel))
        mp = mesh!(ls, mesh; color = (:lightgray, 0.25), transparency = true)
        on(v -> mp.visible = v, mesh_toggle.active)
        meshscatter!(ls, seam; markersize = 1.0, color = seam_color)
        text!(ls, lab; text = seam_text, color = seam_color, align = (:right, :bottom), fontsize = 14)
        csl = lines!(ls, cs; color = :black)
        on(v -> csl.visible = v, central_toggle.active)
        meshscatter!(ls, cells; markersize = 0.8, color = (:gold, 0.6), transparency = true)
        txt = text!(ls, cells; text = cell_text, align = (:right, :bottom), fontsize = 12)
        txt.visible = false
        on(v -> txt.visible = v, labels_toggle.active)
        meshscatter!(ls, sel; markersize = 1.4, color = :red)
    end
    scatter!(lt, t_sel_cp; color = :red, markersize = 10)
    lines!(lt, sel_line; color = :red)

    # ---- per-timepoint state -----------------------------------------------
    scene_center = Ref(Point3f(0))
    scene_extent = Ref(100f0)
    camera_set = Ref(false)
    apply_view!() = begin
        dir = TWISTED_UNTWISTED_VIEWS[something(view_menu.selection[], "Along +AP, DV up")]
        _set_fixed_camera!(lt, scene_center[], scene_extent[], dir)
        _set_fixed_camera!(lu, scene_center[], scene_extent[], dir)
    end

    function selected_raw(dict)
        raw = get(raw_for_display, something(cell_menu.selection[], start_name), nothing)
        (isnothing(raw) || !haskey(dict, raw)) ? nothing : raw
    end

    function update_timepoint!(tp)
        idx = findfirst(==(tp), collect(cell_key_range))
        isnothing(idx) && return
        tp_marker[] = Float32(tp)
        model = try mts(idx) catch; missing end
        dict = try ShroffCelegansModels.twisted_annotations(dataset, idx) catch; missing end
        if ismissing(model) || isnothing(model) || ismissing(dict)
            twisted_title[] = "Twisted; tp = $tp (no model / annotations: outlier or missing)"
            untwisted_title[] = "Untwisted (straightened); tp = $tp"
            info_text[] = "No spline model or annotations for timepoint $tp."
            return
        end
        twisted_title[] = "Twisted; idx = $idx, tp = $tp"
        untwisted_title[] = "Untwisted (straightened); idx = $idx, tp = $tp"
        smodel = ShroffCelegansModels.StraightenedCelegansModel(model)
        P = ShroffCelegansModels.Point3d

        # seam cells: R (spline 1) first, then L (spline 17); names are
        # alternating L,R in the lattice so the R rows are the even ones.
        n_seam = length(ShroffCelegansModels.seam_cell_pts(model, 0)) ÷ 2
        seam_color[] = [fill(TWISTED_UNTWISTED_R_COLOR, n_seam); fill(TWISTED_UNTWISTED_L_COLOR, n_seam)]
        seam_text[] = String.([model.names[2:2:end]; model.names[1:2:end]])
        t_seam[] = swapyz_scale.(ShroffCelegansModels.seam_cell_pts(model, 0))
        u_seam[] = swapyz_scale.(ShroffCelegansModels.seam_cell_pts(smodel, 0))
        t_seam_lab[] = t_seam[] .- Ref(Point3f(2, 0, 0))
        u_seam_lab[] = u_seam[] .- Ref(Point3f(2, 0, 0))

        t_cs[] = swapyz_scale.(ShroffCelegansModels.central_spline(model).(LinRange(0, 1, length(model))))
        u_cs[] = swapyz_scale.(ShroffCelegansModels.central_spline(smodel).(LinRange(0, 1, length(smodel))))
        tmesh[] = ShroffCelegansModels.get_model_contour_mesh(model; transform_points = swapyz_scale)
        umesh[] = ShroffCelegansModels.get_model_contour_mesh(smodel; transform_points = swapyz_scale)

        keys_ = collect(keys(dict))
        pts = [P(dict[k]...) for k in keys_]
        upts = try ShroffCelegansModels.untwist_annotations(model, pts) catch; fill(P(NaN, NaN, NaN), length(pts)) end
        t_cells[] = swapyz_scale.(Point3f.(pts))
        u_cells[] = swapyz_scale.(Point3f.(upts))
        cell_text[] = [String(get(mapping, Symbol(k), k)) for k in keys_]

        raw = selected_raw(dict)
        if isnothing(raw)
            t_sel[] = Point3f[]; u_sel[] = Point3f[]; t_sel_cp[] = Point3f[]; sel_line[] = Point3f[]
            info_text[] = "$(something(cell_menu.selection[], "")) is not annotated at timepoint $tp."
        else
            p = P(dict[raw]...)
            u = ShroffCelegansModels.untwist_annotation(model, p)
            t_sel[] = [swapyz_scale(Point3f(p))]
            u_sel[] = [swapyz_scale(Point3f(u))]
            _, ncp, _ = ShroffCelegansModels.nearest_central_pt(model, [p], [1.0, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40, 1.45, 1.5, 2.0, 2.5])
            t_sel_cp[] = [swapyz_scale(Point3f(only(ncp)))]
            sel_line[] = [t_sel[][1], t_sel_cp[][1]]
            dR = _min_dist_to_transverse_spline(model, 1, p) * ShroffCelegansModels.voxel_size
            dL = _min_dist_to_transverse_spline(model, 17, p) * ShroffCelegansModels.voxel_size
            side = u[1] < 0 ? "L" : "R"
            closer = dR < dL ? "R" : "L"
            info_text[] = string(
                something(cell_menu.selection[], ""), "  —  untwisted x(LR)=", round(u[1] * ShroffCelegansModels.voxel_size; digits = 1),
                " µm, y(DV)=", round(u[2] * ShroffCelegansModels.voxel_size; digits = 1),
                " µm, z(AP)=", round(u[3] * ShroffCelegansModels.voxel_size; digits = 1),
                " µm   |   untwist side: ", side,
                "   |   distance to R spline (1): ", round(dR; digits = 1), " µm, to L spline (17): ", round(dL; digits = 1),
                " µm → closer to ", closer,
                side == closer ? "" : "   ⚠ untwist side and nearest spline disagree")
        end

        if !camera_set[]
            c = Point3f(sum(t_cs[]) / length(t_cs[]))
            ext = Float32(maximum(norm.(t_cs[] .- Ref(c))) + 20)
            scene_center[] = c; scene_extent[] = max(ext, 50f0)
            # the untwisted body is straight along AP; reuse the twisted centre
            # so both cameras match exactly
            apply_view!()
            camera_set[] = true
        end
        state_listener === nothing || state_listener(String(something(cell_menu.selection[], "")), tp)
    end

    on(tp_slider.value) do tp; update_timepoint!(tp); end
    on(cell_menu.selection) do _; update_timepoint!(tp_slider.value[]); end
    on(view_menu.selection) do _; apply_view!(); end
    on(reset_button.clicks) do _
        camera_set[] = false
        update_timepoint!(tp_slider.value[])
    end
    on(trace_button.clicks) do _
        name = something(cell_menu.selection[], start_name)
        raw = get(raw_for_display, name, nothing)
        isnothing(raw) && return
        P = ShroffCelegansModels.Point3d
        out = Point2f[]
        for (idx, tp) in enumerate(cell_key_range)
            model = try mts(idx) catch; missing end
            (ismissing(model) || isnothing(model)) && continue
            dict = try ShroffCelegansModels.twisted_annotations(dataset, idx) catch; missing end
            (ismissing(dict) || !haskey(dict, raw)) && continue
            u = try ShroffCelegansModels.untwist_annotation(model, P(dict[raw]...)) catch; continue end
            push!(out, Point2f(tp, u[1] * ShroffCelegansModels.voxel_size))
        end
        trace_pts[] = out
        ax_trace.title = "LR coordinate of $name (x < 0 is the L side)"
        isempty(out) || autolimits!(ax_trace)
    end

    update_timepoint!(start_tp)
    return f
end
