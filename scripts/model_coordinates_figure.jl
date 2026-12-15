# Simplified schematic of the spline model and its (z, r, θ) coordinates, as a
# twisted / straightened pair of vector PDFs for Illustrator.
#
# Each figure keeps only:
#   - right seam spline (θ = 0°, green), left seam spline (θ = 180°, magenta),
#   - central spline (red),
#   - three other longitudinal splines (θ = 45°, 90°, 270°, grey),
#   - three cross sections, at the anterior end, a chosen seam cell (default V1)
#     and the posterior end, each the Fourier-series interpolant in θ through
#     the 32 spline points at that z (dark grey rings), labelled with their z,
#   - the local coordinate frame at the middle cross section: z (tangent to the central
#     spline, anterior → posterior), r (radial, from the central spline) and θ
#     (counter-clockwise from the right seam spline).
#
# Straightening (StraightenedCelegansModel) puts spline i at the fixed angle
# θ_i = 360°(i-1)/32 around a straight central axis, at the same radius
# r = |spline_i(p) − central(p)| and at z = arc length of the central spline.
#
# The twisted figure uses the same camera and scale as twisted_model_figure.jl,
# the straightened one the same as its straightened figure, so each pair
# overlays in Illustrator. Labels are placed outside the drawing with leader
# arrows (rows above/below for wide drawings, columns for tall ones) that do
# not cross where avoidable.
#
# Usage:
#   julia --project=web scripts/model_coordinates_figure.jl [dataset_RegB_dir] [timepoint|middle] [cross_section_cell]
# Default timepoint: DEFAULT_TIMEPOINT (pre-2-fold). Each figure carries a timestamp line.

include(joinpath(@__DIR__, "twisted_model_figure.jl"))   # remap_path, pick_timepoint, fourier_cross_section, colours
using ShroffCelegansModels: transverse_spline, StraightenedCelegansModel
using LinearAlgebra: norm, normalize, cross, dot
using ShroffCelegansModels.GeometryBasics: Vec3

const OTHER_COLOR = RGBf(0.45, 0.45, 0.45)
const AXIS_COLOR = RGBf(0.1, 0.1, 0.1)

# Rich-text helpers: italic (Helvetica Oblique) math variables, bold italic vectors.
it(t) = rich(t; font = :italic)
bi(t) = rich(t; font = :bold_italic)

const SPLINE_IDS = (1, 5, 9, 17, 25)            # θ = 0°, 45°, 90°, 180°, 270°
θdeg(i) = round(Int, 360 * (i - 1) / 32)

"""
    model_geometry(spl, cen, ps, imain, T)

Geometry of one figure in display coordinates (µm, via the linear map `T`):
the splines in `SPLINE_IDS`, the central spline, Fourier cross sections at
the spline parameters `ps`, and the local (r, θ, z) frame at `ps[imain]`.
"""
function model_geometry(spl, cen, ps, imain, T; n_samples = 400, ring_samples = 256)
    s = LinRange(0, 1, n_samples)
    curves = Dict(i => T.(spl(i).(s)) for i in SPLINE_IDS)
    central = T.(cen.(s))
    rings = [T.(fourier_cross_section([spl(i)(p) for i in 1:32], ring_samples)) for p in ps]
    p = ps[imain]
    c = T(cen(p))
    ε = 1e-4
    t = normalize(Vec3f(T(cen(min(p + ε, 1.0))) - T(cen(max(p - ε, 0.0)))))
    pts = Dict(i => T(spl(i)(p)) for i in SPLINE_IDS)
    perp(v) = (v = Vec3f(v); v - dot(v, t) * t)
    e1 = normalize(perp(pts[1] - c)); e2 = normalize(perp(pts[9] - c) - dot(perp(pts[9] - c), e1) * e1)
    handed = dot(cross(e1, e2), t)   # +1: θ is counter-clockwise viewed from posterior
    ring = rings[imain]
    k = round(Int, 45 / 360 * ring_samples) + 1               # θ = 45°: spline 5
    ρ = 0.45f0 * norm(pts[5] - c)
    arc = [c + ρ * normalize(perp(ring[j] - c)) for j in 1:k]
    zend = c + 1.4f0 * norm(pts[5] - c) * t
    return (; curves, central, rings, c, t, pts, arc, zend, handed)
end

# 2-D arrow (data units), V head sized in pixels via `s` (pixels per µm).
function arrow2!(ax, a, b, s; color = AXIS_COLOR, linewidth = 2, head_px = 14)
    a = Point2f(a); b = Point2f(b)
    d = normalize(Vec2f(b - a)); n = Vec2f(-d[2], d[1]); h = Float32(head_px / s)
    lines!(ax, [a, b]; color, linewidth)
    lines!(ax, [b - h * d + 0.45f0 * h * n, b, b - h * d - 0.45f0 * h * n]; color, linewidth)
end

project_geometry(g, b) = (P = x -> project2(b, x);
    (; curves = Dict(i => P.(c) for (i, c) in g.curves), central = P.(g.central), rings = [P.(r) for r in g.rings],
       c = P(g.c), pts = Dict(i => P(x) for (i, x) in g.pts), arc = P.(g.arc), zend = P(g.zend)))

function schematic_labels(g2, zs, imain, cell; straightened::Bool, n_samples = 400)
    at(curve, f) = curve[clamp(round(Int, f * n_samples), 1, n_samples)]
    bs = "natural cubic B-spline"
    zfmt(z) = string(round(z; digits = 1))
    θs(i) = θdeg(i)
    spl_text(i, name) = straightened ?
        rich("$name ", it("r"), subscript("$i"), "(", it("z"), "), ", it("θ"), " = $(θs(i))° ($bs)") :
        rich("$name, ", it("θ"), " = $(θs(i))° ($bs)")
    ct = straightened ? rich("Central spline, straight: ", it("r"), " = 0 ($bs)") :
                        rich("Central spline, ", it("r"), " = 0 ($bs)")
    # Fourier series around the cross section: radius (straightened) or position (twisted) vs θ
    fourier = straightened ?
        rich(it("r"), "(", it("z"), ", ", it("θ"), ") = Σ", subscript(it("k")), " ", it("a"), subscript(it("k")),
             "(", it("z"), ") ", it("e"), superscript(it("ikθ"))) :
        rich(bi("x"), "(", it("z"), ", ", it("θ"), ") = Σ", subscript(it("k")), " ", bi("c"), subscript(it("k")),
             "(", it("z"), ") ", it("e"), superscript(it("ikθ")))
    xt = rich("Cross section at $cell, ", it("z"), " = $(zfmt(zs[imain])) µm: ", fourier, " (Fourier series in ", it("θ"), ")")
    at_t = rich("Anterior end, ", it("z"), " = 0 µm")
    pt_t = rich("Posterior end, ", it("z"), " = $(zfmt(zs[end])) µm (body length)")
    lab(a, t, c; fs = 24, side = :auto) = (; anchor = Point2f(a), text = t, color = c, fontsize = fs, side)
    top(r) = argmax(last, r)
    bot(r) = argmin(last, r)
    # where along each curve the leader points (fraction of the spline parameter);
    # straightened: spread out so the labels fit in rows with vertical leaders
    f = straightened ? (r = 0.27, l = 0.22, s5 = 0.72, s9 = 0.12, s25 = 0.62, c = 0.85) :
                       (r = 0.22, l = 0.62, s5 = 0.33, s9 = 0.12, s25 = 0.75, c = 0.85)
    return [
        lab(at(g2.curves[1], f.r), spl_text(1, "Right seam spline"), R_TEXT_COLOR),
        lab(at(g2.curves[17], f.l), spl_text(17, "Left seam spline"), L_COLOR),
        lab(at(g2.curves[5], f.s5), spl_text(5, "Longitudinal spline"), OTHER_COLOR),
        lab(at(g2.curves[9], f.s9), spl_text(9, "Longitudinal spline"), OTHER_COLOR),
        lab(at(g2.curves[25], f.s25), spl_text(25, "Longitudinal spline"), OTHER_COLOR),
        lab(at(g2.central, f.c), ct, C_COLOR; side = :bottom),
        lab(top(g2.rings[imain]), xt, RING_GREY; side = :top),
        lab(straightened ? bot(g2.rings[1]) : top(g2.rings[1]), at_t, AXIS_COLOR; side = straightened ? :bottom : :auto),
        lab(straightened ? bot(g2.rings[end]) : top(g2.rings[end]), pt_t, AXIS_COLOR; side = straightened ? :bottom : :auto),
    ]
end

"""A label after layout: the label spec, text position, alignment, and leader start."""
struct PlacedLabel{L}
    l::L
    pos::Point2f
    align::Tuple{Symbol, Symbol}
    start::Point2f
end

# Do segments (a, b) and (c, d) cross? (proper intersection only)
function segments_cross(a, b, c, d)
    o(p, q, r) = sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    return o(a, b, c) * o(a, b, d) < 0 && o(c, d, a) * o(c, d, b) < 0
end

# Rough rendered width (px) of a LaTeX label, for packing.
plaintext(t::AbstractString) = t
plaintext(t::Makie.RichText) = join(plaintext.(t.children))
# Rough rendered width (px) of a label in Helvetica, for packing.
est_width(t, fs) = 0.55 * fs * length(plaintext(t)) + 12

"""
    layout_labels(labels, geom, s)

Place labels in rows above or below the drawing `geom` (2-D points, µm),
on the side of the drawing's middle where the anchor lies. `s` is pixels per µm. A label goes in the innermost row, at
the horizontal position nearest its anchor, where it overlaps neither another
label nor another label's leader, and where its own leader crosses no label
in the inner rows. Returns (text position, alignment, leader start) per label.
"""
function layout_labels(labels, geom, s; gap_px = 50, row_px = 58, pad_px = 18)
    ytop = maximum(last, geom); ybot = minimum(last, geom)
    out = PlacedLabel{eltype(labels)}[]
    segs = Tuple{Point2f, Point2f}[]          # all leaders placed so far (both sides)
    ymid = (ytop + ybot) / 2
    sideof(l) = l.side != :auto ? l.side : l.anchor[2] >= ymid ? :top : :bottom
    for side in (:top, :bottom)
        ls = [l for l in labels if sideof(l) == side]
        sort!(ls; by = l -> abs(l.anchor[1]))          # centre first: the crowded ring
        boxes = Dict{Int, Vector{Tuple{Float64, Float64}}}()   # label extents per row (µm)
        leaders = Tuple{Float64, Float64, Int}[]               # (x at label, x at anchor, row)
        rowy(r) = side == :top ? ytop + (gap_px + (r - 1) * row_px) / s : ybot - (gap_px + (r - 1) * row_px) / s
        for l in ls
            w = est_width(l.text, l.fontsize) / s; pad = pad_px / s
            ax_ = l.anchor[1]
            placed = false
            shifts = vcat(0.0, [k * σ * 20 / s for k in 1:150 for σ in (-1, 1)])
            cands = [(r, sh) for r in 1:12 for sh in shifts]
            # cost in px: sideways shift (slanted leader) vs. one more row out
            sort!(cands; by = c -> abs(c[2]) * s + 60 * (c[1] - 1))
            for strict in (true, false), (r, shift) in cands
                x = ax_ + shift
                lo, hi = x - w / 2 - pad, x + w / 2 + pad
                # no overlap with labels in this row, nor with leaders passing through it
                any(iv -> !(hi < iv[1] || lo > iv[2]), get(boxes, r, [])) && continue
                any(ld -> ld[3] > r && lo < max(ld[1], ld[2]) && hi > min(ld[1], ld[2]), leaders) && continue
                # own leader (label → anchor) must not pass through labels in inner rows:
                # check the leader's x where it crosses the middle of each inner row
                y = rowy(r)
                ay = l.anchor[2]
                hmid = (side == :top ? 0.5 : -0.5) * l.fontsize / s
                crosses_inner = any(1:r-1) do rr
                    yr = rowy(rr) + hmid
                    xx = x + (ax_ - x) * (yr - y) / (ay - y)
                    any(iv -> iv[1] - pad < xx < iv[2] + pad, get(boxes, rr, []))
                end
                crosses_inner && continue
                # own leader must not cross any other leader
                st = Point2f(x, side == :top ? y - 6 / s : y + 6 / s)
                strict && any(sg -> segments_cross(st, l.anchor, sg[1], sg[2]), segs) && continue
                push!(segs, (st, l.anchor))
                push!(get!(boxes, r, Tuple{Float64, Float64}[]), (x - w / 2, x + w / 2))
                push!(leaders, (x, ax_, r))
                push!(out, PlacedLabel(l, Point2f(x, y), (:center, side == :top ? :bottom : :top), st))
                placed = true
                break
            end
            placed || error("could not place label $(l.text)")
            # (a label placed with strict = false has a leader that crosses another)
        end
    end
    return out
end

"""
    layout_labels_columns(labels, geom, s)

For a tall drawing: labels go in a column to the left or right of `geom`
(whichever side of the drawing's centre the anchor is on), stacked in the
order of their anchors' heights so that the leaders on one side do not cross,
and spaced at least one row apart.
"""
function layout_labels_columns(labels, geom, s; gap_px = 60, row_px = 44)
    xl = minimum(first, geom); xr = maximum(first, geom); xmid = (xl + xr) / 2
    out = PlacedLabel{eltype(labels)}[]
    for side in (:left, :right)
        ls = sort([l for l in labels if (l.anchor[1] < xmid) == (side == :left)]; by = l -> -l.anchor[2])
        isempty(ls) && continue
        d = row_px / s
        ys = [l.anchor[2] for l in ls]
        for i in 2:length(ys)                     # push down to keep spacing
            ys[i] = min(ys[i], ys[i - 1] - d)
        end
        # centre the stack on the anchors (shift up by half the accumulated drift)
        shift = (sum(l.anchor[2] for l in ls) - sum(ys)) / length(ys)
        ys .+= shift
        x = side == :left ? xl - gap_px / s : xr + gap_px / s
        for (l, y) in zip(ls, ys)
            st = Point2f(side == :left ? x + 6 / s : x - 6 / s, y)
            push!(out, PlacedLabel(l, Point2f(x, y), (side == :left ? :right : :left, :center), st))
        end
    end
    return out
end

function draw_figure(g2, placed, limits, s)
    fig, ax = scaled_axis(limits, s)
    for i in (5, 9, 25)
        lines!(ax, g2.curves[i]; color = OTHER_COLOR, linewidth = 1.5)
    end
    for r in g2.rings
        lines!(ax, [r; r[1:1]]; color = RING_GREY, linewidth = 1.5)
    end
    lines!(ax, g2.curves[1]; color = R_COLOR, linewidth = 2.5)
    lines!(ax, g2.curves[17]; color = L_COLOR, linewidth = 2.5)
    lines!(ax, g2.central; color = C_COLOR, linewidth = 2.5)
    for i in SPLINE_IDS
        c = i == 1 ? R_COLOR : i == 17 ? L_COLOR : OTHER_COLOR
        scatter!(ax, [g2.pts[i]]; color = c, markersize = 11, strokecolor = :black, strokewidth = 0.75)
    end
    scatter!(ax, [g2.c]; color = C_COLOR, markersize = 11, strokecolor = :black, strokewidth = 0.75)
    q = g2.pts[5]
    arrow2!(ax, g2.c, q, s)                                      # r (to spline 5, θ = 45°)
    lines!(ax, g2.arc; color = AXIS_COLOR, linewidth = 1.5)      # θ from 0° to 45°
    arrow2!(ax, g2.arc[end - 1], g2.arc[end], s; linewidth = 1.5, head_px = 11)
    arrow2!(ax, g2.c, g2.zend, s)                                # z
    # glyph labels directly beside their arrows
    dr = normalize(Vec2f(q - g2.c)); nr = Vec2f(-dr[2], dr[1])
    text!(ax, (g2.c + q) / 2 + (16 / s) * nr; text = it("r"), fontsize = 34, color = AXIS_COLOR,
          align = (nr[1] < 0 ? :right : :left, :center))
    k = length(g2.arc); am = g2.arc[(k + 1) ÷ 2]
    da = normalize(Vec2f(am - g2.c))
    text!(ax, am + (12 / s) * da; text = it("θ"), fontsize = 34, color = AXIS_COLOR,
          align = (da[1] < 0 ? :right : :left, :center))
    dz = normalize(Vec2f(g2.zend - g2.c))
    text!(ax, g2.zend + (14 / s) * dz; text = it("z"), fontsize = 34, color = AXIS_COLOR,
          align = (dz[1] < 0 ? :right : :left, dz[2] < 0 ? :top : :bottom))
    # θ tick labels directly beside their points, offset away from the ring centre
    for (i, c) in ((1, R_TEXT_COLOR), (9, OTHER_COLOR), (17, L_COLOR), (25, OTHER_COLOR))
        t = rich(it("θ"), " = $(θdeg(i))°")
        dp = normalize(Vec2f(g2.pts[i] - g2.c))
        text!(ax, g2.pts[i] + (12 / s) * dp; text = t, color = c, fontsize = 22,
              align = (dp[1] < -0.3 ? :right : dp[1] > 0.3 ? :left : :center, dp[2] < 0 ? :top : :bottom))
    end
    lc = RGBf(0.3, 0.3, 0.3)
    for pl in placed
        text!(ax, pl.pos; text = pl.l.text, color = pl.l.color, fontsize = pl.l.fontsize, align = pl.align)
        a = pl.l.anchor
        d = normalize(Vec2f(a - pl.start))
        arrow2!(ax, pl.start, a - (7 / s) * d, s; color = lc, linewidth = 1, head_px = 10)
    end
    resize_to_layout!(fig)
    return fig
end

function figure_limits(geom, placed, s)
    xs = Float64.(first.(geom)); ys = Float64.(last.(geom))
    for pl in placed
        w = est_width(pl.l.text, pl.l.fontsize) / s
        h = pl.align[1]
        append!(xs, h == :right ? (pl.pos[1] - w, pl.pos[1]) : h == :left ? (pl.pos[1], pl.pos[1] + w) :
                                  (pl.pos[1] - w / 2, pl.pos[1] + w / 2))
        append!(ys, (pl.pos[2] - 1.6 * pl.l.fontsize / s, pl.pos[2] + 1.6 * pl.l.fontsize / s))
    end
    m = 30 / s
    return (minimum(xs) - m, maximum(xs) + m, minimum(ys) - m, maximum(ys) + m)
end

function model_coordinates_figures(
    dataset_path::AbstractString = DEFAULT_DATASET;
    timepoint::Union{Integer, Nothing} = DEFAULT_TIMEPOINT,
    cross_section_cell::AbstractString = "V1",
    twisted_azimuth = TWISTED_AZIMUTH,      # same view as twisted_model_figure
    twisted_elevation = TWISTED_ELEVATION,
    elevation = STRAIGHTENED_ELEVATION,   # straightened camera: above the body
    yaw = STRAIGHTENED_YAW,               # straightened camera: towards the posterior
    px_per_um = PX_PER_UM,
    outdir::AbstractString = joinpath(@__DIR__, "..", "figures"),
)
    ds = ShroffCelegansModels.NormalizedDataset(remap_path(dataset_path))
    mts = ShroffCelegansModels.ModelTimeSeries(ds)
    idx, tp, model = pick_timepoint(ds, mts, timepoint)
    knots_p = interpolation_points(model)
    l_names = String.(ShroffCelegansModels.Types.names(model))[1:2:end]
    j = findfirst(n -> startswith(n, cross_section_cell), l_names)
    isnothing(j) && error("no lattice knot named $(cross_section_cell)* (have $(l_names))")
    ps = [0.0, knots_p[j], 1.0]          # anterior end, chosen cross section, posterior end
    imain = 2

    smodel = StraightenedCelegansModel(model)
    vs = ShroffCelegansModels.voxel_size
    zs = [central_spline(smodel)(p)[3] * vs for p in ps]   # arc length from the anterior end (µm)
    @info "Cross sections" timepoint = tp knot = l_names[j] ps zs

    # Twisted: same display transform and camera as twisted_model_figure.
    gt = model_geometry(i -> transverse_splines(model)[i], central_spline(model), ps, imain, rotx_scale)
    # Straightened: x = θ 0°, y = θ 90°, z = AP; rotx_scale gives X = θ 0°, Y = anterior, Z = θ 90°.
    gs = model_geometry(i -> transverse_spline(smodel, i), central_spline(smodel), ps, imain, rotx_scale)
    @info "Frame handedness, +1: θ counter-clockwise viewed from posterior" twisted = gt.handed straightened = gs.handed
    @info "Radius at θ = 45° (µm), same in both" twisted = norm(gt.pts[5] - gt.c) straightened = norm(gs.pts[5] - gs.c)

    s = px_per_um
    parts = splitpath(ds.path)
    i_strain = findfirst(q -> occursin(r"^[A-Z]+\d+", q), parts)
    stem = "$(parts[i_strain])_$(parts[i_strain + 1])_tp$(lpad(tp, 3, '0'))_$(cross_section_cell)"
    mkpath(outdir)
    out = String[]
    for (name, g, b, straight) in (
            ("twisted", gt, ortho_basis(twisted_azimuth, twisted_elevation), false),
            ("straightened", gs, view_basis(elevation, yaw), true))
        g2 = project_geometry(g, b)
        geom = vcat(values(g2.curves)..., g2.central, g2.rings...)
        labels = schematic_labels(g2, zs, imain, l_names[j][1:end-1]; straightened = straight)
        # wide drawings (straightened): label rows above/below; tall ones (twisted): columns left/right
        wx = maximum(first, geom) - minimum(first, geom); hy = maximum(last, geom) - minimum(last, geom)
        placed = wx >= hy ? layout_labels(labels, geom, s) : layout_labels_columns(labels, geom, s)
        fig = draw_figure(g2, placed, figure_limits(geom, placed, s), s)
        add_timestamp!(fig, timestamp_text(ds, idx, tp, model) * " · $name")
        base = joinpath(outdir, "model_coordinates_$(name)_$(stem)")
        save(base * ".pdf", fig; backend = CairoMakie)
        save(base * ".png", fig; backend = CairoMakie, px_per_unit = 1)
        push!(out, base * ".pdf")
    end
    @info "Saved" out
    return out
end

if abspath(PROGRAM_FILE) == @__FILE__
    path = length(ARGS) >= 1 ? ARGS[1] : DEFAULT_DATASET
    tp = length(ARGS) >= 2 ? parse_timepoint_arg(ARGS[2]) : DEFAULT_TIMEPOINT
    cell = length(ARGS) >= 3 ? ARGS[3] : "V1"
    model_coordinates_figures(path; timepoint = tp, cross_section_cell = cell)
end
