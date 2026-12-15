# Vector figures of one worm spline model, twisted (as imaged) and straightened,
# for Illustrator.
#
# Shows the analytical representation of the model at one timepoint (by default
# the first post-twitch timepoint, before the 2-fold stage):
#   - all 32 transverse (longitudinal) natural cubic B-splines (grey),
#   - the right seam spline (1, green) and left seam spline (17, magenta),
#     coloured as in MIPAV's LatticeModel (right = green, left = magenta, centre = red),
#   - the central spline (red),
#   - Fourier-series cross sections at each lattice knot (dark grey rings): the
#     trigonometric interpolant through the 32 spline points of that cross section,
#   - the seam cells, labelled,
#   - a timestamp line above the drawing: strain/embryo, timepoint, and time in
#     minutes post first cleavage on the standardized post-twitch timeline
#     (381-751 mpfc, as in the pipeline exports), plus body length.
#
# The model is projected orthographically to 2-D (a rotation, never a mirror)
# and drawn with lines/scatter/text only, so CairoMakie writes an all-vector
# PDF at a fixed scale (PX_PER_UM). All labels are Helvetica, loaded from the
# macOS system font collection, so they import into Illustrator as editable
# Helvetica text; the script therefore needs macOS.
#
# Usage:
#   julia --project=web scripts/twisted_model_figure.jl [dataset_RegB_dir] [timepoint|middle]
#
# writes figures/twisted_model_*.pdf and figures/straightened_model_*.pdf (+ .png
# previews). Defaults to OD1599_NU 112619_Pos0 at timepoint DEFAULT_TIMEPOINT;
# `middle` picks the middle of its post-twitch range instead. The data are read from the /Volumes/shroff mount.

using ShroffCelegansModels
using ShroffCelegansModels: transverse_splines, central_spline
using ShroffCelegansModels.BSplineKit.SplineInterpolations: interpolation_points
using ShroffCelegansModels.FFTW: fft, ifft
using CairoMakie
using LinearAlgebra: norm, normalize, cross, dot
using ShroffCelegansModels.GeometryBasics: Vec3

const DEFAULT_DATASET = "/Volumes/shroff/shrofflab/OD1599_NU/112619_Pos0/Decon_reg/RegB"
# First post-twitch timepoint of the default embryo (start of its cell key range):
# body length 90.8 µm, i.e. before the 2-fold stage. `nothing` = middle of the range.
const DEFAULT_TIMEPOINT = 8
# Standardized post-twitch timeline used by the pipeline exports (resave_for_ben,
# explicit_export): the cell-key range maps linearly onto 381-751 min post first cleavage.
const MPFC_RANGE = (381, 751)

const R_COLOR = RGBf(0, 1, 0)        # MIPAV right
const L_COLOR = RGBf(1, 0, 1)        # MIPAV left
const C_COLOR = RGBf(1, 0, 0)        # MIPAV centre
const SPLINE_GREY = RGBf(0.6, 0.6, 0.6)
const RING_GREY = RGBf(0.35, 0.35, 0.35)
# Pure green labels are hard to read on white; use a darker shade for text only.
const R_TEXT_COLOR = RGBf(0, 0.6, 0)

# Display transform: a proper rotation of +90° about x, (x, y, z) -> (x, -z, y),
# scaled to µm. It puts image y (DV) on the display vertical like
# `swapyz_scale`, but unlike that axis swap (a reflection, det = -1) it does
# not mirror the embryo, so the handedness of L/R and of θ is preserved.
rotx_scale(p) = Point3f(p[1], -p[3], p[2]) * Float32(ShroffCelegansModels.voxel_size)

# Default view of the twisted embryo, shared by every twisted figure so they
# all appear in the same orientation (and, at the same px_per_um, the same scale).
const TWISTED_AZIMUTH = 0.0
const TWISTED_ELEVATION = 0.08π
const PX_PER_UM = 20.0

"""
    ortho_basis(azimuth, elevation)

Orthographic camera like Makie's Axis3: the viewer sits in direction
`v = (cos el cos az, cos el sin az, sin el)` with world +z up. Returns the screen
`right` and `up` vectors; `right × up = v`, so projecting is a rotation (no mirror).
"""
function ortho_basis(azimuth, elevation)
    v = Vec3(cos(elevation) * cos(azimuth), cos(elevation) * sin(azimuth), sin(elevation))
    right = normalize(cross(Vec3(0.0, 0.0, 1.0), v))
    up = cross(v, right)
    return (; v, right, up)
end
project2(b, p) = Point2f(dot(Vec3(p...), b.right), dot(Vec3(p...), b.up))

# Default view of the straightened worm (shared by every straightened figure).
const STRAIGHTENED_ELEVATION = deg2rad(35)
const STRAIGHTENED_YAW = deg2rad(35)

"""
    view_basis(elevation, yaw)

Camera for the straightened worm in `rotx_scale` coordinates (X = θ 0°,
Y = anterior, Z = θ 90°): the viewer is posterior (yaw), left and above
(elevation); the screen is then rotated so the straight AP axis is exactly
horizontal with anterior on the left. `right × up = v`: a rotation, no mirror.
"""
function view_basis(elevation, yaw)
    v = normalize(Vec3(-cos(elevation) * cos(yaw), -sin(yaw), sin(elevation) * cos(yaw)))
    y = Vec3(0.0, -1.0, 0.0)                       # posterior → screen right
    right = normalize(y - dot(y, v) * v)
    up = cross(v, right)
    @assert dot(cross(right, up), v) > 0.999
    return (; v, right, up)
end

# All labels are set in Helvetica, which Illustrator has, so text imports as
# editable Helvetica text. macOS ships Helvetica as a font collection; Makie's
# font lookup only finds its first face, so load the faces by index.
const HELVETICA_TTC = "/System/Library/Fonts/Helvetica.ttc"
const _HELVETICA = Ref{Any}(nothing)
function helvetica_fonts()
    if _HELVETICA[] === nothing
        FTA = CairoMakie.Makie.FreeTypeAbstraction
        face(i) = (fm = FTA.newface_mmapped(HELVETICA_TTC, i); FTA.FTFont(fm[1], true, fm[2]))
        f = (; regular = face(0), bold = face(1), italic = face(2), bold_italic = face(3))
        @assert f.italic.style_name == "Oblique" && f.bold.style_name == "Bold"
        _HELVETICA[] = f
    end
    return _HELVETICA[]
end

"""2-D axis with fixed µm scale `s` (px per µm) over `limits = (x0, x1, y0, y1)`."""
function scaled_axis(limits, s)
    (x0, x1, y0, y1) = limits
    fig = Figure(; figure_padding = 0, backgroundcolor = :white, fonts = helvetica_fonts())
    ax = Axis(fig[1, 1]; width = Fixed((x1 - x0) * s), height = Fixed((y1 - y0) * s), aspect = DataAspect())
    hidedecorations!(ax); hidespines!(ax)
    limits!(ax, x0, x1, y0, y1)
    return fig, ax
end

# Map live Linux /nearline paths to the Mac mount.
remap_path(p) = replace(p, r"^/nearline/shroff" => "/Volumes/shroff")

"""
    fourier_cross_section(pts, M)

Trigonometric (Fourier-series) interpolation of a closed curve sampled at the
`N` points `pts` (equally spaced in angle). Returns `M` points (M a multiple of
N) along the band-limited closed curve that passes through every input point.
"""
function fourier_cross_section(pts::AbstractVector, M::Integer)
    N = length(pts)
    iseven(N) || error("expected an even number of points")
    M % N == 0 || error("M must be a multiple of N")
    X = [Float64(p[d]) for p in pts, d in 1:3]          # N × 3
    F = fft(X, 1)
    G = zeros(ComplexF64, M, 3)
    h = N ÷ 2
    G[1:h, :] .= F[1:h, :]                              # frequencies 0 … h-1
    G[end-h+2:end, :] .= F[h+2:end, :]                  # frequencies -(h-1) … -1
    G[h+1, :] .= F[h+1, :] ./ 2                         # split Nyquist term
    G[end-h+1, :] .+= F[h+1, :] ./ 2
    Y = real.(ifft(G, 1)) .* (M / N)
    # Interpolation check: every (M/N)-th sample reproduces the input.
    @assert maximum(abs.(Y[1:(M ÷ N):end, :] .- X)) < 1e-9 * max(1.0, maximum(abs.(X)))
    P = eltype(pts)
    return [P(Y[i, 1], Y[i, 2], Y[i, 3]) for i in 1:M]
end

# Join several polylines into one NaN-separated vector (one plot object).
function join_polylines(curves)
    PT = length(first(first(curves))) == 2 ? Point2f : Point3f
    out = PT[]
    for c in curves
        append!(out, PT.(c))
        push!(out, PT(NaN))
    end
    return out
end

"""Standardized minutes post first cleavage of range index `idx` (1-based) of `n`."""
standard_mpfc(idx, n) = MPFC_RANGE[1] + (MPFC_RANGE[2] - MPFC_RANGE[1]) * (idx - 1) / max(n - 1, 1)

"""One-line timestamp for a figure: dataset, timepoint, standardized time, body length."""
function timestamp_text(ds, idx, tp, model)
    parts = splitpath(ds.path)
    i = findfirst(q -> occursin(r"^[A-Z]+\d+", q), parts)
    who = isnothing(i) ? basename(ds.path) : join(parts[i:min(i + 1, end)], " ")
    n = length(range(ds.cell_key))
    mpfc = round(standard_mpfc(idx, n); digits = 1)
    L = round(ShroffCelegansModels.Types.model_length(model) * ShroffCelegansModels.voxel_size; digits = 1)
    return "$who · timepoint $tp · $mpfc min post first cleavage (standardized) · body length $L µm"
end

"""Put the timestamp above the drawing (editable Helvetica text) and refit the figure."""
function add_timestamp!(fig, text; fontsize = 14)
    Label(fig[0, 1], text; halign = :left, fontsize, color = :black, tellwidth = false,
          padding = (4, 4, 6, 4))
    resize_to_layout!(fig)
    return fig
end

parse_timepoint_arg(a) = a == "middle" ? nothing : parse(Int, a)

function pick_timepoint(ds, mts, requested)
    r = collect(range(ds.cell_key))
    target = isnothing(requested) ? length(r) ÷ 2 + 1 : findfirst(==(requested), r)
    isnothing(target) && error("timepoint $requested not in $(first(r)):$(last(r))")
    # search outward from the target for a non-outlier timepoint with a model
    for d in 0:length(r)
        for idx in unique((target - d, target + d))
            1 <= idx <= length(r) || continue
            r[idx] in ds.cell_key.outliers && continue
            model = try mts(idx) catch; missing end
            (ismissing(model) || isnothing(model)) && continue
            return idx, r[idx], model
        end
    end
    error("no valid timepoint found in $(ds.path)")
end

function twisted_model_figure(
    dataset_path::AbstractString = DEFAULT_DATASET;
    timepoint::Union{Integer, Nothing} = DEFAULT_TIMEPOINT,
    n_samples::Integer = 400,
    ring_samples::Integer = 256,
    cross_sections_between::Integer = 0,
    azimuth::Real = TWISTED_AZIMUTH,
    elevation::Real = TWISTED_ELEVATION,
    px_per_um::Real = PX_PER_UM,
    outdir::AbstractString = joinpath(@__DIR__, "..", "figures"),
    save_png_only::Bool = false,
    name_suffix::AbstractString = "",
    straightened::Bool = false,    # draw the straightened model instead (same seam labels, rings)
    straightened_elevation::Real = STRAIGHTENED_ELEVATION,
    straightened_yaw::Real = STRAIGHTENED_YAW,
)
    ds = ShroffCelegansModels.NormalizedDataset(remap_path(dataset_path))
    mts = ShroffCelegansModels.ModelTimeSeries(ds)
    idx, tp, model = pick_timepoint(ds, mts, timepoint)
    r = range(ds.cell_key)
    @info "Using timepoint" tp idx range = "$(first(r)):$(last(r))"

    if straightened
        smodel = ShroffCelegansModels.StraightenedCelegansModel(model)
        splines = [ShroffCelegansModels.transverse_spline(smodel, i) for i in 1:32]
        cspline = central_spline(smodel)
    else
        splines = transverse_splines(model)
        cspline = central_spline(model)
    end
    nsp = length(splines)
    @assert nsp == 32 "expected 32 transverse splines, got $nsp"
    s = LinRange(0, 1, n_samples)
    T = rotx_scale     # display coordinates in µm, rotation only (no mirroring)

    spline_pts = [T.(sp.(s)) for sp in splines]
    central_pts = T.(cspline.(s))

    knots_p = interpolation_points(model)
    ring_p = if cross_sections_between > 0
        vcat([collect(LinRange(knots_p[i], knots_p[i + 1], cross_sections_between + 2))[1:end-1]
              for i in 1:length(knots_p) - 1]..., knots_p[end])
    else
        collect(knots_p)
    end
    rings = map(ring_p) do p
        ring = fourier_cross_section([sp(p) for sp in splines], ring_samples)
        ring = T.(ring)
        push!(ring, first(ring))   # close it
    end

    # seam cells: spline 1 = right, spline 17 = left; names alternate L, R
    names = String.(ShroffCelegansModels.Types.names(model))
    r_pts = T.(splines[1].(knots_p))
    l_pts = T.(splines[17].(knots_p))
    r_names = names[2:2:end]
    l_names = names[1:2:end]

    # Orthographic projection to 2-D (vector output, fixed µm scale).
    b = straightened ? view_basis(straightened_elevation, straightened_yaw) : ortho_basis(azimuth, elevation)
    P(x) = project2(b, x)
    spline_pts = [P.(c) for c in spline_pts]
    central_pts = P.(central_pts)
    rings = [P.(c) for c in rings]
    r_pts = P.(r_pts); l_pts = P.(l_pts)
    allp = vcat(spline_pts..., central_pts)
    m = 4.0   # µm margin for labels
    limits = (minimum(first, allp) - m, maximum(first, allp) + m, minimum(last, allp) - m, maximum(last, allp) + m)
    fig, ax = scaled_axis(limits, px_per_um)

    other = [spline_pts[i] for i in 1:nsp if i ∉ (1, 17)]
    lines!(ax, join_polylines(other); color = SPLINE_GREY, linewidth = 0.75)
    lines!(ax, join_polylines(rings); color = RING_GREY, linewidth = 0.75)
    lines!(ax, spline_pts[1]; color = R_COLOR, linewidth = 2.5)
    lines!(ax, spline_pts[17]; color = L_COLOR, linewidth = 2.5)
    lines!(ax, central_pts; color = C_COLOR, linewidth = 2.5)
    # Lattice knots named H*, V*, T*, Q* are seam cells; the others (e.g. a0, a1,
    # a2) are extra lattice points. Those get a small hollow marker and no label.
    is_seam(n) = occursin(r"^(H\d|V\d|T|Q)", n)
    rs = is_seam.(r_names); ls = is_seam.(l_names)
    scatter!(ax, r_pts[.!rs]; color = :white, markersize = 7, strokecolor = R_COLOR, strokewidth = 1.25)
    scatter!(ax, l_pts[.!ls]; color = :white, markersize = 7, strokecolor = L_COLOR, strokewidth = 1.25)
    scatter!(ax, r_pts[rs]; color = R_COLOR, markersize = 11, strokecolor = :black, strokewidth = 0.75)
    scatter!(ax, l_pts[ls]; color = L_COLOR, markersize = 11, strokecolor = :black, strokewidth = 0.75)
    text!(ax, r_pts[rs]; text = r_names[rs], color = R_TEXT_COLOR, fontsize = 16,
          align = (:left, :bottom), offset = (5, 3))
    text!(ax, l_pts[ls]; text = l_names[ls], color = L_COLOR, fontsize = 16,
          align = (:right, :top), offset = (-5, -3))
    add_timestamp!(fig, timestamp_text(ds, idx, tp, model) * (straightened ? " · straightened" : ""))

    mkpath(outdir)
    parts = splitpath(ds.path)
    i_strain = findfirst(p -> occursin(r"^[A-Z]+\d+", p), parts)
    strain = isnothing(i_strain) ? "dataset" : parts[i_strain]
    embryo = isnothing(i_strain) || i_strain == length(parts) ? "" : "_" * parts[i_strain + 1]
    base = joinpath(outdir, "$(straightened ? "straightened" : "twisted")_model_$(strain)$(embryo)_tp$(lpad(tp, 3, '0'))$(name_suffix)")
    save_png_only || save(base * ".pdf", fig; backend = CairoMakie)
    save(base * ".png", fig; backend = CairoMakie, px_per_unit = 1)
    @info "Saved" pdf = base * ".pdf" png = base * ".png" n_rings = length(rings)
    return fig, base
end

if abspath(PROGRAM_FILE) == @__FILE__
    path = length(ARGS) >= 1 ? ARGS[1] : DEFAULT_DATASET
    tp = length(ARGS) >= 2 ? parse_timepoint_arg(ARGS[2]) : DEFAULT_TIMEPOINT
    twisted_model_figure(path; timepoint = tp)
    twisted_model_figure(path; timepoint = tp, straightened = true)
end
