"""
Second left/right assessment: distance from a named cell (default RIBL) to the
model's RIGHT transverse spline (index 1) and LEFT transverse spline (index 17),
measured against the whole continuous curves (dense sampling), not just the
11 seam-cell knots. Also reports which of the 32 transverse splines is nearest
(angle index k: angle = (k-1)/32 * 360 deg from the "right" vector; 1 = right,
17 = left, 9/25 = the two normal-direction extremes) and the cell's distance to
the central spline, so a left cell should show d17 < d1 and a nearest-spline
index near 17.

Per timepoint it records (voxels; *_um = voxels * voxel_size):
  d_right, t_right   min distance to spline 1 and the spline parameter there
  d_left,  t_left    min distance to spline 17 and the parameter there
  closer             "R" if d_right < d_left else "L"
  nearest_k, d_nearest, nearest_t   nearest of all 32 splines
  nearest_side       "R" if nearest_k in 1..8 or 26..32 (|angle| < 90 deg from
                     right) else "L" (10..24); k = 9, 25 -> "N" (normal axis)
  d_center, t_center distance to central spline and parameter
  untwist_x, untwist_y   signed coordinates from untwist_annotation, for comparison
  d_right_at_tc, d_left_at_tc   distances to the two splines evaluated at the
                     central-spline-nearest parameter t_center (same AP level)

Env: RIBL_GROUPS (default OD1599_NU), RIBL_DATASET (path substring),
     RIBL_CELLS (default RIBL,RIBR), RIBL_OUT_DIR, RIBL_NSAMPLES (default 4001).
"""

using Dates: now, format
using Statistics: median
using LinearAlgebra: norm
using ShroffCelegansModels
using ShroffCelegansModels: read_config_json, NormalizedDataset, ModelTimeSeries,
                             twisted_annotations, resolve_mapped_key, untwist_annotation,
                             transverse_spline, central_spline, voxel_size
using ShroffCelegansModels.CSV
using ShroffCelegansModels.DataFrames

const NSPLINES = 32

function nearest_on_curve(f, ts, p)
    best = Inf; bt = NaN
    for t in ts
        d = norm(f(t) - p)
        if d < best
            best = d; bt = t
        end
    end
    return best, bt
end

function nearest_side(k)
    k == 9 || k == 25 ? "N" : (k <= 8 || k >= 26) ? "R" : "L"
end

function analyze_splines(model, p::AbstractVector{<:Real}; nsamples = 4001)
    p = collect(Float64, p)
    ts = range(0.0, 1.0; length = nsamples)
    P = ShroffCelegansModels.Point3d
    dists = Vector{Float64}(undef, NSPLINES)
    tbest = Vector{Float64}(undef, NSPLINES)
    for k in 1:NSPLINES
        s = transverse_spline(model, k)
        dists[k], tbest[k] = nearest_on_curve(t -> s(t), ts, p)
    end
    kn = argmin(dists)
    cs = central_spline(model)
    dc, tc = nearest_on_curve(t -> cs(t), ts, p)
    s1, s17 = transverse_spline(model, 1), transverse_spline(model, 17)
    u = untwist_annotation(model, P(p...))
    return (
        d_right = dists[1], t_right = tbest[1],
        d_left = dists[17], t_left = tbest[17],
        closer = dists[1] < dists[17] ? "R" : "L",
        nearest_k = kn, d_nearest = dists[kn], nearest_t = tbest[kn],
        nearest_side = nearest_side(kn),
        d_center = dc, t_center = tc,
        d_right_at_tc = norm(s1(tc) - p), d_left_at_tc = norm(s17(tc) - p),
        closer_at_tc = norm(s1(tc) - p) < norm(s17(tc) - p) ? "R" : "L",
        untwist_x = Float64(u[1]), untwist_y = Float64(u[2]),
        untwist_side = u[1] < 0 ? "L" : "R",
    )
end

function scan_dataset(ds::NormalizedDataset, cells, nsamples)
    mts = ModelTimeSeries(ds)
    rows = NamedTuple[]
    for (i, tp) in enumerate(range(ds.cell_key))
        model = try mts(i) catch; missing end
        ismissing(model) && continue
        dict = try twisted_annotations(ds, i) catch; missing end
        ismissing(dict) && continue
        for cell in cells
            key = resolve_mapped_key(dict, ds.cell_key, cell)
            isnothing(key) && continue
            res = try analyze_splines(model, dict[key]; nsamples) catch err
                @warn "analyze failed" ds.path tp cell exception = err
                continue
            end
            push!(rows, merge((dataset = ds.path, cell = cell, timepoint = tp, index = i), res,
                              (d_right_um = res.d_right * voxel_size, d_left_um = res.d_left * voxel_size)))
        end
    end
    return rows
end

function summarize(r, path)
    for cell in unique(getproperty.(r, :cell))
        c = filter(x -> x.cell == cell, r)
        n = length(c)
        frac(f) = round(count(f, c) / n; digits = 3)
        println("\n== $path  $cell  ($n timepoints)")
        println("  closer to LEFT spline 17 (whole curve): ", frac(x -> x.closer == "L"),
                "   at same AP level (t_center): ", frac(x -> x.closer_at_tc == "L"),
                "   nearest-of-32 on left half: ", frac(x -> x.nearest_side == "L"),
                "   untwist side=L: ", frac(x -> x.untwist_side == "L"))
        println("  median d_left / d_right (µm): ", round(median(getproperty.(c, :d_left)) * voxel_size; digits = 2), " / ",
                round(median(getproperty.(c, :d_right)) * voxel_size; digits = 2))
        println("  nearest spline index counts: ",
                sort(collect(Dict(k => count(x -> x.nearest_k == k, c) for k in unique(getproperty.(c, :nearest_k))))))
        println("  timepoints closer to RIGHT spline: ", [x.timepoint for x in c if x.closer == "R"])
        println("  timepoints closer to RIGHT at same AP level: ", [x.timepoint for x in c if x.closer_at_tc == "R"])
        for x in c
            x.timepoint in (c[1].timepoint, c[1].timepoint + 1) &&
                println("  tp ", x.timepoint, ": d_left ", round(x.d_left; digits = 1), "  d_right ", round(x.d_right; digits = 1),
                        "  (same-AP: ", round(x.d_left_at_tc; digits = 1), " / ", round(x.d_right_at_tc; digits = 1),
                        ")  nearest spline k=", x.nearest_k, "  untwist x=", round(x.untwist_x; digits = 1))
        end
    end
end

function main()
    groups = split(get(ENV, "RIBL_GROUPS", "OD1599_NU"), ",")
    filt = get(ENV, "RIBL_DATASET", "")
    cells = String.(split(get(ENV, "RIBL_CELLS", "RIBL,RIBR"), ","))
    nsamples = parse(Int, get(ENV, "RIBL_NSAMPLES", "4001"))
    out_dir = get(ENV, "RIBL_OUT_DIR", "/data/annotations/lattice_orientation")
    mkpath(out_dir)
    _, _, datasets = read_config_json(ShroffCelegansModels.config_path)
    all_rows = NamedTuple[]
    for g in groups, ds in get(datasets, g, NormalizedDataset[])
        occursin(filt, ds.path) || continue
        @info "Scanning" ds.path cells
        append!(all_rows, scan_dataset(ds, cells, nsamples))
    end
    isempty(all_rows) && (@warn "No rows produced"; return)
    out = joinpath(out_dir, "ribl_spline_distances_" * format(now(), "yyyy_mm_dd_HHMMSS") * ".csv")
    CSV.write(out, DataFrame(all_rows))
    @info "Wrote" out rows = length(all_rows)
    for p in unique(getproperty.(all_rows, :dataset))
        summarize(filter(x -> x.dataset == p, all_rows), p)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    main()
end
