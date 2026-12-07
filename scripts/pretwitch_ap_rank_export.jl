# Rank late-pretwitch cells by their EARLY-POSTTWITCH anterior-posterior (AP) position
# and export per-frame pretwitch coordinates colored by that rank, for the
# interactive 3D viewer (scripts/pretwitch_ap_rank_viewer.html).
#
# Usage:
#   julia --project=. scripts/pretwitch_ap_rank_export.jl [posttwitch_csv] [out_dir] [t0] [t1]
#
#   posttwitch_csv  explicit-schema posttwitch CSV from the recompute pipeline
#                   (columns lineage_name, minutes_post_first_cleavage, AP_micrometers, ...)
#                   default: tmp_posttwitch/posttwitch_2026_06_13_163834.csv (a stale local
#                   snapshot; the live one is on the PVC under /data/annotations/recompute/)
#   out_dir         default: pretwitch_ap_rank/
#   t0, t1          early-posttwitch averaging window in MPFC, default 381 390
#
# Outputs (in out_dir):
#   early_posttwitch_ap_rank.csv   one row per annotated posttwitch cell
#   pretwitch_cell_colors.csv      one row per pretwitch lineage name ever present
#   data.json                      frames + colors for the viewer
#
# Pretwitch cells that are ANCESTORS of annotated posttwitch cells (earlier frames,
# before the terminal divisions) take the mean percentile of their annotated
# descendants; `n_desc` and `pct_sd` say how much that mean is hiding.

using CSV, DataFrames, Statistics, JSON3, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
post_csv = length(ARGS) >= 1 ? ARGS[1] : joinpath(ROOT, "tmp_posttwitch", "posttwitch_2026_06_13_163834.csv")
out_dir  = length(ARGS) >= 2 ? ARGS[2] : joinpath(ROOT, "pretwitch_ap_rank")
t0       = length(ARGS) >= 3 ? parse(Float64, ARGS[3]) : 381.0
t1       = length(ARGS) >= 4 ? parse(Float64, ARGS[4]) : 390.0
pre_csv  = joinpath(ROOT, "ryan_data", "final_20251205_pre-twitch_coords.csv")
isfile(post_csv) || error("posttwitch CSV not found: $post_csv\n" *
    "Pass the pipeline's posttwitch_<ts>.csv (from /data/annotations/recompute/ on the PVC) as the first argument.")
const VOXEL_UM = 0.1625      # same as get_pretwitch_explicit_df
const PRE_MPFC_OFFSET = 20   # pretwitch time 0 == 20 MPFC
mkpath(out_dir)

# ── Lineage ancestry across founder renames (P0→AB,P1; P1→EMS,P2; ...) ─────────
const FOUNDERS = [  # longest/most specific first
    "EMS" => "P0pa", "AB" => "P0a", "MS" => "P0paa", "E" => "P0pap", "C" => "P0ppa",
    "D" => "P0pppa", "Z2" => "P0ppppa", "Z3" => "P0ppppp",
    "P0" => "P0", "P1" => "P0p", "P2" => "P0pp", "P3" => "P0ppp", "P4" => "P0pppp",
]
function canonical(name::AbstractString)
    for (f, expansion) in FOUNDERS
        if startswith(name, f) && all(in("aplrdv"), name[length(f)+1:end])
            return expansion * name[length(f)+1:end]
        end
    end
    return "?" * name   # unknown naming: only matches itself
end
is_ancestor_or_self(anc, desc) = startswith(canonical(desc), canonical(anc))

# ── Early posttwitch AP → rank ───────────────────────────────────────────────
post = CSV.read(post_csv, DataFrame)
early = subset(post, :minutes_post_first_cleavage => ByRow(t -> t0 <= t <= t1))
ap = combine(groupby(early, :lineage_name), :AP_micrometers => mean => :early_AP_um,
             nrow => :n_timepoints)
sort!(ap, :early_AP_um)
n = nrow(ap)
ap.rank = 1:n                                   # 1 = most anterior
ap.percentile = (ap.rank .- 1) ./ (n - 1)        # 0 = anterior, 1 = posterior

# ── Pretwitch frames ─────────────────────────────────────────────────────────
pre = CSV.read(pre_csv, DataFrame)
pre.cell = String.(strip.(pre.cell))
times = sort(unique(pre.time))
last_names = Set(pre.cell[pre.time .== maximum(times)])
ap.present_in_last_pretwitch_frame = [c in last_names for c in ap.lineage_name]
CSV.write(joinpath(out_dir, "early_posttwitch_ap_rank.csv"), ap)

names = sort(unique(pre.cell))
idx = Dict(c => i - 1 for (i, c) in enumerate(names))   # 0-based for JS
pct_of = Dict(zip(ap.lineage_name, ap.percentile))
ap_of = Dict(zip(ap.lineage_name, ap.early_AP_um))
cells = map(names) do c
    d = [p for p in ap.lineage_name if is_ancestor_or_self(c, p)]
    pcts = [pct_of[p] for p in d]
    (n = c, nd = length(d), ex = haskey(pct_of, c),
     v = isempty(d) ? nothing : round(mean(pcts); digits = 4),
     sd = length(d) < 2 ? 0.0 : round(std(pcts); digits = 4),
     ap = isempty(d) ? nothing : round(mean(ap_of[p] for p in d); digits = 2))
end
CSV.write(joinpath(out_dir, "pretwitch_cell_colors.csv"),
    DataFrame(lineage_name = names, n_annotated_descendants = [c.nd for c in cells],
              exact_posttwitch_match = [c.ex for c in cells],
              mean_percentile = [something(c.v, missing) for c in cells],
              percentile_sd = [c.sd for c in cells],
              mean_early_AP_um = [something(c.ap, missing) for c in cells]))

# Spearman ρ between each pretwitch axis and posttwitch AP percentile, per frame
tiedrank(x) = (p = sortperm(x); r = similar(x, Float64); r[p] = 1:length(x); r)
spearman(a, b) = length(a) < 3 ? NaN : cor(tiedrank(a), tiedrank(b))
g = groupby(pre, :time; sort = true)
frames = Vector{Vector{Float64}}()
rho = Dict(:x => Float64[], :y => Float64[], :z => Float64[])
ncol = Int[]
for sub in g
    push!(frames, round.(vec(permutedims(hcat([idx[c] for c in sub.cell], sub.x, sub.y, sub.z))); digits = 1))
    keep = [cells[idx[c]+1].v !== nothing for c in sub.cell]
    v = Float64[cells[idx[c]+1].v for c in sub.cell[keep]]
    push!(ncol, count(keep))
    for ax in (:x, :y, :z)
        push!(rho[ax], round(spearman(Float64.(sub[keep, ax]), v); digits = 4))
    end
end
for ax in (:x, :y, :z)
    @printf "ρ(%s, AP pct): first %.3f  max|ρ| %.3f  last %.3f\n" ax rho[ax][1] maximum(abs, filter(!isnan, rho[ax])) rho[ax][end]
end

open(joinpath(out_dir, "data.json"), "w") do io
    JSON3.write(io, (
        source = (posttwitch = basename(post_csv), pretwitch = basename(pre_csv),
                  window = [t0, t1], n_ranked = n),
        voxel_um = VOXEL_UM, mpfc = times .+ PRE_MPFC_OFFSET,
        cells = cells, frames = frames, ncolored = ncol,
        rho = NamedTuple(ax => [isnan(r) ? nothing : r for r in rho[ax]] for ax in (:x, :y, :z)),
    ))
end
println("ranked $n posttwitch cells; ", count(ap.present_in_last_pretwitch_frame),
        " present by name in last pretwitch frame; ", length(names), " pretwitch lineage names")
println("wrote ", out_dir)

# Viewer: copy the template beside data.json (fetch mode, e.g. for hosting) and write a
# standalone copy with the data inlined (double-click to open from disk).
template = read(joinpath(@__DIR__, "pretwitch_ap_rank_viewer.html"), String)
write(joinpath(out_dir, "index.html"), template)
marker = """<script id="data" type="application/json"></script>"""
@assert occursin(marker, template)
write(joinpath(out_dir, "pretwitch_ap_rank_standalone.html"),
      replace(template, marker => """<script id="data" type="application/json">""" *
                                   read(joinpath(out_dir, "data.json"), String) * "</script>"))
println("viewer: ", joinpath(out_dir, "pretwitch_ap_rank_standalone.html"))
