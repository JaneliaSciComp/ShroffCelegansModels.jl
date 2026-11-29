"""
Left/right sanity check for a named cell (default RIBL, RIBR) against the
seam cells, per timepoint, computed three independent ways so a *display*
bug can be told apart from a *calculation* bug:

1. RAW: read each timepoint's `lattice.csv` directly and split the seam-cell
   rows by the L/R suffix of their names. No spline model involved.
2. MODEL: the same distances using `seam_cell_pts(model, 0)` — the points the
   apps draw and the QC / untwisting code uses (spline 1 = "R", spline 17 = "L").
3. UNTWIST: the signed LR coordinate from `untwist_annotation` (+ = toward the
   R-named seam cells, - = toward the L-named ones).

For a correctly handled left-side cell (e.g. RIBL) all three should say "closer
to L" at every timepoint, and RAW and MODEL distances should agree to
numerical precision. Any disagreement localizes the bug.

Env / args:
  RIBL_GROUPS      comma list of strain groups to scan (default "OD1599_NU")
  RIBL_DATASET     substring filter on the dataset path (default: all in group)
  RIBL_CELLS       comma list of cell display names (default "RIBL,RIBR")
  RIBL_OUT_DIR     output dir (default /data/annotations/lattice_orientation)
Writes `ribl_seam_distances_<timestamp>.csv` and prints a per-dataset summary.
"""

using Dates: now, format
using Statistics: median, mean
using LinearAlgebra: norm
using ShroffCelegansModels
using ShroffCelegansModels: read_config_json, NormalizedDataset, ModelTimeSeries,
                             twisted_annotations, resolve_mapped_key, untwist_annotation,
                             seam_cell_pts, voxel_size
using ShroffCelegansModels.CSV
using ShroffCelegansModels.DataFrames

const NaNs = (; n = NaN)

side_of_name(n::AbstractString) = endswith(n, "L") ? 'L' : endswith(n, "R") ? 'R' : '?'

# Raw seam-cell positions from a lattice DataFrame, split by name suffix.
function raw_seam_sets(df::DataFrame)
    names = String.(string.(df[:, 1]))
    pts = [collect(Float64, (df[i, 2], df[i, 3], df[i, 4])) for i in 1:nrow(df)]
    sides = side_of_name.(names)
    L = [(names[i], pts[i]) for i in eachindex(names) if sides[i] == 'L']
    R = [(names[i], pts[i]) for i in eachindex(names) if sides[i] == 'R']
    # Strict alternation expected by build_celegans_model: odd rows L, even rows R.
    alternating = all(sides[1:2:end] .== 'L') && all(sides[2:2:end] .== 'R')
    return L, R, alternating
end

nearest(set, p) = begin
    d = [norm(q - p) for (_, q) in set]
    i = argmin(d)
    (name = set[i][1], dist = d[i], mean = mean(d))
end

# Analyse one timepoint. `p` is the cell position (voxels), `lattice` a
# DataFrame, `model` the spline model built from the same file.
function analyze(lattice::DataFrame, model, p::AbstractVector{<:Real}; has_cross_sections = missing)
    p = collect(Float64, p)
    L, R, alternating = raw_seam_sets(lattice)
    nL, nR = nearest(L, p), nearest(R, p)

    # Same-AP-level pair: the lattice pair (L_j, R_j) whose midpoint is nearest.
    npair = min(length(L), length(R))
    mids = [(L[j][2] + R[j][2]) / 2 for j in 1:npair]
    j = argmin([norm(m - p) for m in mids])
    dL_pair, dR_pair = norm(L[j][2] - p), norm(R[j][2] - p)

    # RAW lateral coordinate, no splines / nearest-central-point: project p onto
    # each lattice pair's L->R axis (+ = toward R). Reported for the AP-nearest
    # pair (j) and as the median over all pairs (robust near the lattice ends).
    lat = [begin
               ax = R[q][2] - L[q][2]
               sum((p - mids[q]) .* ax) / norm(ax)
           end for q in 1:npair]

    # MODEL: seam_cell_pts = [spline1 (R) ; spline17 (L)], 11 each.
    mp = seam_cell_pts(model, 0)
    half = length(mp) ÷ 2
    mR = [collect(Float64, q) for q in mp[1:half]]
    mL = [collect(Float64, q) for q in mp[half+1:end]]
    mdR = [norm(q - p) for q in mR]
    mdL = [norm(q - p) for q in mL]

    # RAW vs MODEL agreement, per pair (lattice order == model knot order).
    rawdR = [norm(q - p) for (_, q) in R]
    rawdL = [norm(q - p) for (_, q) in L]
    k = min(length(rawdR), length(mdR))
    agree = max(maximum(abs.(rawdR[1:k] .- mdR[1:k])), maximum(abs.(rawdL[1:k] .- mdL[1:k])))

    u = untwist_annotation(model, ShroffCelegansModels.Point3d(p...))
    ux, uy = Float64(u[1]), Float64(u[2])

    return (
        lattice_alternating_LR = alternating,
        n_L = length(L), n_R = length(R),
        raw_nearest_L = nL.name, raw_nearest_L_vox = nL.dist, raw_mean_L_vox = nL.mean,
        raw_nearest_R = nR.name, raw_nearest_R_vox = nR.dist, raw_mean_R_vox = nR.mean,
        raw_closer = nL.dist < nR.dist ? "L" : "R",
        pair_name_L = L[j][1], pair_name_R = R[j][1],
        pair_L_vox = dL_pair, pair_R_vox = dR_pair,
        pair_closer = dL_pair < dR_pair ? "L" : "R",
        pair_index = j, pair_mid_dist_vox = norm(mids[j] - p),
        raw_lateral_nearest_pair_vox = lat[j],
        raw_lateral_median_vox = median(lat),
        raw_lateral_side = lat[j] < 0 ? "L" : "R",
        raw_lateral_median_side = median(lat) < 0 ? "L" : "R",
        model_nearest_L_vox = minimum(mdL), model_nearest_R_vox = minimum(mdR),
        model_closer = minimum(mdL) < minimum(mdR) ? "L" : "R",
        raw_vs_model_max_abs_diff_vox = agree,
        untwist_x_vox = ux, untwist_y_vox = uy,
        untwist_side = ux < 0 ? "L" : "R",
        has_cross_sections = has_cross_sections,
    )
end

function scan_dataset(ds::NormalizedDataset, cells::Vector{String})
    mts = ModelTimeSeries(ds)
    range_ = range(ds.cell_key)
    rows = NamedTuple[]
    for (i, tp) in enumerate(range_)
        model = try mts(i) catch; missing end
        ismissing(model) && continue
        dict = try twisted_annotations(ds, i) catch; missing end
        ismissing(dict) && continue
        lattice = try
            CSV.read(ShroffCelegansModels.get_lattice_filepath(ds, tp), DataFrame)
        catch
            continue
        end
        for cell in cells
            key = resolve_mapped_key(dict, ds.cell_key, cell)
            isnothing(key) && continue
            xs = isdir(joinpath(dirname(ShroffCelegansModels.get_lattice_filepath(ds, tp)), "..", "model_crossSections"))
            res = try analyze(lattice, model, dict[key]; has_cross_sections = xs) catch err
                @warn "analyze failed" ds.path tp cell exception = err
                continue
            end
            push!(rows, merge((dataset = ds.path, cell = cell, timepoint = tp, index = i,
                               raw_key = string(key)), res))
        end
    end
    return rows
end

function summarize(rows, path)
    for cell in unique(getproperty.(rows, :cell))
        r = filter(x -> x.cell == cell, rows)
        n = length(r)
        println("\n== $path  $cell  ($n timepoints)")
        frac(f) = round(count(f, r) / n; digits = 3)
        println("  raw closer=L: ", frac(x -> x.raw_closer == "L"),
                "   pair closer=L: ", frac(x -> x.pair_closer == "L"),
                "   model closer=L: ", frac(x -> x.model_closer == "L"),
                "   untwist side=L: ", frac(x -> x.untwist_side == "L"))
        println("  lattice rows not strictly L/R alternating: ", count(x -> !x.lattice_alternating_LR, r))
        println("  raw vs model max |diff| (vox): ", round(maximum(x -> x.raw_vs_model_max_abs_diff_vox, r); sigdigits = 3))
        println("  raw lateral side=L (nearest pair): ", frac(x -> x.raw_lateral_side == "L"),
                "   (median over pairs): ", frac(x -> x.raw_lateral_median_side == "L"),
                "   lateral!=untwist: ", count(x -> x.raw_lateral_side != x.untwist_side, r))
        println("  cross-section dirs present: ", count(x -> x.has_cross_sections === true, r), "/", n)
        println("  raw!=model closer: ", count(x -> x.raw_closer != x.model_closer, r),
                "   raw!=untwist: ", count(x -> x.raw_closer != x.untwist_side, r))
        println("  median nearest-L / nearest-R (µm): ",
                round(median(getproperty.(r, :raw_nearest_L_vox)) * voxel_size; digits = 2), " / ",
                round(median(getproperty.(r, :raw_nearest_R_vox)) * voxel_size; digits = 2))
        flips = [x.timepoint for x in r if x.raw_closer != r[1].raw_closer]
        println("  timepoints whose closer side differs from the first: ", isempty(flips) ? "none" : flips)
        for x in r
            x.timepoint in (r[1].timepoint, r[1].timepoint + 1) &&
                println("  tp ", x.timepoint, ": nearest L ", round(x.raw_nearest_L_vox; digits = 1), " (", x.raw_nearest_L,
                        ") vs R ", round(x.raw_nearest_R_vox; digits = 1), " (", x.raw_nearest_R,
                        "); untwist x = ", round(x.untwist_x_vox; digits = 1))
        end
    end
end

function main()
    groups = split(get(ENV, "RIBL_GROUPS", "OD1599_NU"), ",")
    filt = get(ENV, "RIBL_DATASET", "")
    cells = String.(split(get(ENV, "RIBL_CELLS", "RIBL,RIBR"), ","))
    out_dir = get(ENV, "RIBL_OUT_DIR", "/data/annotations/lattice_orientation")
    mkpath(out_dir)

    _, _, datasets = read_config_json(ShroffCelegansModels.config_path)
    all_rows = NamedTuple[]
    for g in groups, ds in get(datasets, g, NormalizedDataset[])
        occursin(filt, ds.path) || continue
        @info "Scanning" ds.path cells
        append!(all_rows, scan_dataset(ds, cells))
    end
    isempty(all_rows) && (@warn "No rows produced"; return)
    # Write results first so a summary bug can never lose a long scan.
    out = joinpath(out_dir, "ribl_seam_distances_" * format(now(), "yyyy_mm_dd_HHMMSS") * ".csv")
    CSV.write(out, DataFrame(all_rows))
    @info "Wrote" out rows = length(all_rows)
    for p in unique(getproperty.(all_rows, :dataset))
        summarize(filter(x -> x.dataset == p, all_rows), p)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    main()
end
