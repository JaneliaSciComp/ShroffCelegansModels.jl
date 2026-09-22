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
