# MP4 companion to scripts/pretwitch_ap_rank_viewer.html: the pretwitch embryo over time,
# cells colored by early-posttwitch AP percentile (from scripts/pretwitch_ap_rank_export.jl).
#
#   julia --project=. scripts/pretwitch_ap_rank_export.jl          # writes pretwitch_ap_rank/*.csv
#   julia +1.12 --project=web scripts/pretwitch_ap_rank_movie.jl [colors_csv] [out_mp4] [fps]
#   PRETWITCH_STILLS="300,326,350,380" julia +1.12 --project=web ...   # PNG stills instead
#
# CairoMakie (no GPU/display needed; GLMakie segfaults in GLFW without a monitor).
#
# Panels: two 3D views (looking straight along z and along y),
# pretwitch x vs posttwitch AP percentile, and Spearman ρ(x, percentile) over time.

using CairoMakie, Printf
using ShroffCelegansModels: CSV
using DataFrames

const ROOT = normpath(joinpath(@__DIR__, ".."))
colors_csv = length(ARGS) >= 1 ? ARGS[1] : joinpath(ROOT, "pretwitch_ap_rank", "pretwitch_cell_colors.csv")
out_mp4    = length(ARGS) >= 2 ? ARGS[2] : joinpath(ROOT, "pretwitch_ap_rank", "pretwitch_ap_rank.mp4")
fps        = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 24
const VOXEL_UM = 0.1625
const OFFSET = 20  # pretwitch time 0 == 20 MPFC

pre = CSV.read(joinpath(ROOT, "ryan_data", "final_20251205_pre-twitch_coords.csv"), DataFrame)
pre.cell = String.(strip.(pre.cell))
cc = CSV.read(colors_csv, DataFrame)
pct = Dict(r.lineage_name => r.mean_percentile for r in eachrow(cc))   # missing = no annotated descendant

# µm, centered on the all-frame centroid; image y flipped so it points up
cx, cy, cz = (sum(pre[!, a]) / nrow(pre) for a in (:x, :y, :z))
pre.X = (pre.x .- cx) .* VOXEL_UM
pre.Y = -(pre.y .- cy) .* VOXEL_UM
pre.Z = (pre.z .- cz) .* VOXEL_UM
pre.p = [get(pct, c, missing) for c in pre.cell]
times = sort(unique(pre.time))
groups = Dict(k.time => g for (k, g) in pairs(groupby(pre, :time)))
xmin, xmax = extrema(pre.X)

# Spearman ρ(x, percentile) per frame (colored cells only)
function ranks(v)
    p = sortperm(v); r = similar(v, Float64); r[p] = 1:length(v); r
end
function pearson(a, b)
    ma, mb = sum(a) / length(a), sum(b) / length(b)
    sum((a .- ma) .* (b .- mb)) / sqrt(sum((a .- ma) .^ 2) * sum((b .- mb) .^ 2))
end
ncol = [count(!ismissing, groups[t].p) for t in times]
rho = map(times) do t
    g = groups[t]; k = .!ismissing.(g.p)
    count(k) < 3 ? NaN : pearson(ranks(g.X[k]), ranks(Float64.(g.p[k])))
end
valid = [i for i in eachindex(rho) if ncol[i] >= 100 && !isnan(rho[i])]
ipeak = valid[argmax(rho[valid])]
@printf "ρ peak at %d min (ρ = %.3f)\n" times[ipeak] + OFFSET rho[ipeak]

# ── Figure ──────────────────────────────────────────────────────────────────
CairoMakie.activate!(px_per_unit = 1)
set_theme!(fontsize = 18)
fig = Figure(size = (1920, 1080), backgroundcolor = :white)
ti = Observable(length(times))
frame = lift(i -> groups[times[i]], ti)
col_df = lift(g -> g[.!ismissing.(g.p), :], frame)
gray_df = lift(g -> g[ismissing.(g.p), :], frame)
pos(df) = Point3f.(df.X, df.Y, df.Z)

Label(fig[0, 1:2], lift(i -> @sprintf("Pretwitch embryo at %d min post first cleavage — cells colored by early posttwitch AP rank", times[i] + OFFSET), ti),
      fontsize = 28, font = :bold, halign = :left, tellwidth = false)
Label(fig[0, 3], lift(i -> "$(ncol[i]) of $(nrow(groups[times[i]])) cells colored", ti), halign = :right, tellwidth = false, color = :gray35)

cmap = :viridis
lim = (xmin - 2, xmax + 2, extrema(pre.Y) .+ (-2, 2)..., extrema(pre.Z) .+ (-2, 2)...)
views = [("Looking along z (x–y plane)", -π / 2, π / 2, :z), ("Looking along y (x–z plane)", -π / 2, 0.0, :y)]
for (j, (ttl, az, el, depth)) in enumerate(views)
    ax = Axis3(fig[j, 1:2]; title = ttl, aspect = :data, azimuth = az, elevation = el, limits = lim,
               xlabel = "x (µm)", ylabel = "y (µm)", zlabel = "z (µm)", protrusions = 30,
               xgridvisible = false, ygridvisible = false, zgridvisible = false)
    # hide the axis that points into the screen (its ticks collapse onto the frame)
    for k in (:ticksvisible, :ticklabelsvisible, :labelvisible, :spinesvisible)
        setproperty!(ax, Symbol(depth, k), false)
    end
    if depth === :y   # x ticks land on the top edge at elevation 0; x matches the panel above
        ax.xticklabelsvisible = false; ax.xticksvisible = false; ax.xlabelvisible = false
    end
    scatter!(ax, lift(pos, gray_df); color = (:white, 0.0), strokecolor = (:gray60, 0.7), strokewidth = 1, markersize = 7)
    scatter!(ax, lift(pos, col_df); color = lift(d -> Float64.(d.p), col_df), colormap = cmap, colorrange = (0, 1),
             strokecolor = (:black, 0.45), strokewidth = 0.6, markersize = 13)
end

ax2 = Axis(fig[1, 3]; title = "Order along the eggshell", xlabel = "pretwitch x (µm)",
           ylabel = "posttwitch AP percentile", limits = (xmin - 2, xmax + 2, -0.03, 1.03))
scatter!(ax2, lift(d -> Point2f.(d.X, Float64.(d.p)), col_df); color = lift(d -> Float64.(d.p), col_df),
         colormap = cmap, colorrange = (0, 1), markersize = 7)

ax3 = Axis(fig[2, 3]; title = "Spearman ρ(pretwitch x, AP percentile)", xlabel = "minutes post first cleavage",
           ylabel = "ρ", limits = (times[1] + OFFSET, times[end] + OFFSET, 0.55, 1.0))
lines!(ax3, times .+ OFFSET, rho; color = :black, linewidth = 2)
scatter!(ax3, [times[ipeak] + OFFSET], [rho[ipeak]]; color = :black, markersize = 10)
text!(ax3, times[ipeak] + OFFSET, rho[ipeak]; text = @sprintf("peak %d min, ρ %.3f", times[ipeak] + OFFSET, rho[ipeak]),
      align = (:right, :bottom), offset = (-8, 6), fontsize = 16)
vlines!(ax3, lift(i -> [times[i] + OFFSET], ti); color = "#c8371e", linewidth = 2)

Colorbar(fig[3, 1:3]; colormap = cmap, limits = (0, 1), vertical = false, flipaxis = false, height = 14,
         label = "early posttwitch AP percentile (0 = anterior, rank 1; 1 = posterior)     ○ gray ring = no annotated posttwitch descendant",
         tellwidth = false, width = Relative(0.6))
colsize!(fig.layout, 3, Relative(0.34))

# PRETWITCH_STILLS="300,326,350,380" saves PNG stills at those minutes instead of the movie.
stills = get(ENV, "PRETWITCH_STILLS", "")
if !isempty(stills)
    for m in parse.(Int, split(stills, ","))
        ti[] = clamp(m - OFFSET - times[1] + 1, 1, length(times))
        f = replace(out_mp4, ".mp4" => "_$(m)min.png"); save(f, fig); println("wrote ", f)
    end
    exit()
end

hold = fps  # hold first and last frames ~1 s
seq = vcat(fill(1, hold), 1:length(times), fill(length(times), 2hold))
record(fig, out_mp4, seq; framerate = fps) do i
    ti[] = i
end
println("wrote ", out_mp4, " (", length(seq), " frames @ ", fps, " fps)")
