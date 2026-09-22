"""
    smooth_lattice(avg_models; smooth_factor_r, smooth_factor_θ, smooth_factor_z,
                   edge_pad, taper_width)

Smooth the seam-cell lattice positions extracted from `avg_models` (the same
way the recompute pipeline's "seam_cells" annotation group is built and
smoothed, see `recompute_pipeline.jl` steps 6.25-6.5), independent of the
rest of the annotation-averaging pipeline. Returns a
`Dict{String, @NamedTuple{annotations, positions}}` with a single
`"seam_cells"` key, ready to pass to `save_average_annotations`.
"""
function smooth_lattice(
    avg_models;
    smooth_factor_r = 0.20,
    smooth_factor_θ = 0.20,
    smooth_factor_z = 0.30,
    edge_pad::Int = 0,
    taper_width::Int = 0,
)
    avg_dict = Dict{String, @NamedTuple{annotations::Vector{String}, positions::Vector{Vector{Point{3,Float64}}}}}()
    avg_dict["seam_cells"] = seam_cells_as_annotations(avg_models)
    return smooth_average_annotations(
        avg_dict;
        smooth_factor_r, smooth_factor_θ, smooth_factor_z, edge_pad, taper_width,
    )
end

"""
    smooth_lattice_from_file(avg_models_h5_path; output_filename, smooth_factor_r,
                              smooth_factor_θ, smooth_factor_z, edge_pad, taper_width)

Load `avg_models` from `avg_models_h5_path` (via `load_avg_models`), smooth
the lattice via `smooth_lattice`, and write the result to `output_filename`
(default: `avg_models_h5_path` with a `_smoothed_<token>` suffix, using the
same `r/theta/z[/pad/taper]` token the pipeline embeds in its own smoothed
filenames) via `save_average_annotations`. Returns the output path.
"""
function smooth_lattice_from_file(
    avg_models_h5_path::AbstractString;
    output_filename::Union{Nothing,AbstractString} = nothing,
    smooth_factor_r = 0.20,
    smooth_factor_θ = 0.20,
    smooth_factor_z = 0.30,
    edge_pad::Int = 0,
    taper_width::Int = 0,
)
    avg_models = load_avg_models(avg_models_h5_path)
    smoothed = smooth_lattice(
        avg_models;
        smooth_factor_r, smooth_factor_θ, smooth_factor_z, edge_pad, taper_width,
    )
    out = something(
        output_filename,
        replace(avg_models_h5_path, ".h5" =>
            "_smoothed_$(_smoothing_token(smooth_factor_r, smooth_factor_θ, smooth_factor_z; edge_pad, taper_width)).h5"),
    )
    save_average_annotations(smoothed; filename = out)
    return out
end

_unswapyz_scale(p::P) where {P<:Point3} = P(p[1], p[3], p[2]) / voxel_size

"""
    smooth_lattice_models(avg_models; smooth_factor_r, smooth_factor_θ, smooth_factor_z,
                          edge_pad, taper_width)

Temporally smooth the full lattice underlying `avg_models` — the central
spline and all 32 transverse splines, not just the seam-cell pair
`smooth_lattice` handles — and re-fit a new `CelegansModel` per timepoint
from the smoothed points. Returns a `Vector{CelegansModel}` in the same
order as `avg_models`, suitable for `save_avg_models`.

Each of the 32 transverse splines plus the central spline is treated as one
"channel"; for each, the point at every one of the model's own interpolation
points (knots) is tracked across all timepoints and smoothed via
`smooth_average_annotations` (reused directly, fed a synthetic dict keyed by
spline index rather than cell name). Points are `swapyz_scale`'d before
smoothing — matching `seam_cells_as_annotations` — since `smooth_polar_dct1`
only decomposes points into an anatomically-meaningful cross-sectional
(r,θ)/anterior-posterior split in that coordinate frame; the inverse swap is
applied before re-fitting so the output models stay in `avg_models`' native
frame. Each timepoint keeps its own original knot parameter values — only
the point values at those knots are replaced by their smoothed counterparts,
then re-fit with `interpolate_natural_cubic_spline` (the same fitting
utility `build_model.jl`/`average.jl` use).
"""
function smooth_lattice_models(
    avg_models::AbstractVector;
    smooth_factor_r = 0.20,
    smooth_factor_θ = 0.20,
    smooth_factor_z = 0.30,
    edge_pad::Int = 0,
    taper_width::Int = 0,
)
    n_t = length(avg_models)
    n_splines = num_transverse_splines(avg_models[1])
    model_names = ShroffCelegansModels.Types.names(avg_models[1])
    knots_per_t = [interpolation_points(m) for m in avg_models]

    channel_key(s) = s == 0 ? "central" : "transverse_$(lpad(s, 2, '0'))"
    avg_dict = Dict{String, @NamedTuple{annotations::Vector{String}, positions::Vector{Vector{Point{3,Float64}}}}}()
    for s in 0:n_splines
        spline_of(t) = s == 0 ? central_spline(avg_models[t]) : transverse_spline(avg_models[t], s)
        avg_dict[channel_key(s)] = (;
            annotations = ["k$(lpad(k, 3, '0'))" for k in 1:length(knots_per_t[1])],
            positions = [swapyz_scale.(spline_of(t).(knots_per_t[t])) for t in 1:n_t],
        )
    end

    smoothed = smooth_average_annotations(
        avg_dict;
        smooth_factor_r, smooth_factor_θ, smooth_factor_z, edge_pad, taper_width,
    )

    return map(1:n_t) do t
        new_central = interpolate_natural_cubic_spline(
            knots_per_t[t], _unswapyz_scale.(smoothed["central"].positions[t]))
        new_transverse = map(1:n_splines) do s
            interpolate_natural_cubic_spline(
                knots_per_t[t], _unswapyz_scale.(smoothed[channel_key(s)].positions[t]))
        end
        CelegansModel(new_transverse, new_central, model_names)
    end
end

"""
    smooth_lattice_models_from_file(avg_models_h5_path; output_filename, smooth_factor_r,
                                     smooth_factor_θ, smooth_factor_z, edge_pad, taper_width)

Load `avg_models` from `avg_models_h5_path`, smooth the full lattice via
`smooth_lattice_models`, and save the result via `save_avg_models` — the
same HDF5 structure/format as the input file (one `avg_model_NNN` group per
timepoint, each a real central + 32 transverse spline `CelegansModel`).
Returns the output path.
"""
function smooth_lattice_models_from_file(
    avg_models_h5_path::AbstractString;
    output_filename::Union{Nothing,AbstractString} = nothing,
    smooth_factor_r = 0.20,
    smooth_factor_θ = 0.20,
    smooth_factor_z = 0.30,
    edge_pad::Int = 0,
    taper_width::Int = 0,
)
    avg_models = load_avg_models(avg_models_h5_path)
    smoothed_models = smooth_lattice_models(
        avg_models;
        smooth_factor_r, smooth_factor_θ, smooth_factor_z, edge_pad, taper_width,
    )
    out = something(
        output_filename,
        replace(avg_models_h5_path, ".h5" =>
            "_smoothed_$(_smoothing_token(smooth_factor_r, smooth_factor_θ, smooth_factor_z; edge_pad, taper_width)).h5"),
    )
    save_avg_models(out, smoothed_models)
    return out
end
