"""
Diagnose why `nearest_central_pt` (used by `untwist_annotation`) sometimes picks
a central-spline point on a different body segment than the cell's own AP
position (observed for RIBL: nearest central point at t~0.8-1.0 instead of ~0.27).

Reference AP position `t_ref` = parameter of the closest point on the LEFT
(spline 17) curve — consistent at t~0.23-0.41 for RIBL (a head neuron) across
timepoints; this is an assumption, flagged as such in the output.

Per timepoint it records:
  t_ref, d_c_ref, R_ref, ratio_ref   cell->central distance, max cross-section
                                     radius, and their ratio at the reference position
  t_chosen, d_c_chosen, R_chosen, ratio_chosen   same for what nearest_central_pt chose
  ef_used                            first expansion factor that admitted any point
  t_unbounded, d_unbounded           true unbounded nearest central point
  fold_gap_vox, fold_arc_gap_vox     Euclidean vs arc-length separation between the
                                     central points at t_ref and t_chosen (small
                                     Euclidean + large arc = folded body)
  ux/uy/uz_default                   untwist_annotation default
  ux/uy/uz_forced                    untwist_annotation forced to t_ref's arc distance
  dz_vox                             uz_default - uz_forced (AP error caused by the mismatch)
  mismatch                           |t_chosen - t_ref| > 0.1

Env: RIBL_GROUPS, RIBL_DATASET, RIBL_CELLS, RIBL_OUT_DIR as in ribl_spline_distances.jl.
"""

using Dates: now, format
using Statistics: median
using LinearAlgebra: norm
using ShroffCelegansModels
using ShroffCelegansModels: read_config_json, NormalizedDataset, ModelTimeSeries,
                             twisted_annotations, resolve_mapped_key, untwist_annotation,
                             transverse_spline, central_spline, max_radius_function,
                             nearest_central_pt, voxel_size
using ShroffCelegansModels.CSV
using ShroffCelegansModels.DataFrames

const THRESHOLDS = [1.0, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40, 1.45, 1.5, 2.0, 2.5]  # same as untwist_annotations

function left_curve_param(model, p; nsamples = 4001)
    s = transverse_spline(model, 17)
    ts = range(0.0, 1.0; length = nsamples)
    d = [norm(s(t) - p) for t in ts]
    i = argmin(d)
    return ts[i], d[i]
end

function analyze_mismatch(model, p::AbstractVector{<:Real})
    p = collect(Float64, p)
    P = ShroffCelegansModels.Point3d
    cs = central_spline(model)
    N = length(model)
    z = LinRange(0, 1, N)
    cpts = [collect(Float64, cs(t)) for t in z]
    arc = [0.0; cumsum([norm(cpts[i+1] - cpts[i]) for i in 1:N-1])]
    R = max_radius_function(model).(z)
    dc = [norm(c - p) for c in cpts]

    t_left, d_left = left_curve_param(model, p)
    iref = argmin(abs.(z .- t_left))

    t_ch, _, _ = nearest_central_pt(model, [P(p...)], THRESHOLDS)
    ich = argmin(abs.(z .- only(t_ch)))
    ef_used = NaN
    for ef in THRESHOLDS
        if any(dc .<= R .* ef)
            ef_used = ef; break
        end
    end
    iun = argmin(dc)

    u_def = untwist_annotation(model, P(p...))
    u_frc = untwist_annotation(model, P(p...), arc[iref])

    return (
        t_left_curve = t_left, d_left_curve = d_left,
        t_ref = z[iref], d_c_ref = dc[iref], R_ref = R[iref], ratio_ref = dc[iref] / R[iref],
        t_chosen = z[ich], d_c_chosen = dc[ich], R_chosen = R[ich], ratio_chosen = dc[ich] / R[ich],
        ef_used = ef_used,
        t_unbounded = z[iun], d_unbounded = dc[iun], R_unbounded = R[iun],
        fold_gap_vox = norm(cpts[iref] - cpts[ich]), fold_arc_gap_vox = abs(arc[ich] - arc[iref]),
        central_length_vox = arc[end],
        ux_default = Float64(u_def[1]), uy_default = Float64(u_def[2]), uz_default = Float64(u_def[3]),
        ux_forced = Float64(u_frc[1]), uy_forced = Float64(u_frc[2]), uz_forced = Float64(u_frc[3]),
        dz_vox = Float64(u_def[3]) - Float64(u_frc[3]),
        side_default = u_def[1] < 0 ? "L" : "R", side_forced = u_frc[1] < 0 ? "L" : "R",
        mismatch = abs(z[ich] - z[iref]) > 0.1,
    )
end

function scan_dataset(ds::NormalizedDataset, cells)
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
            res = try analyze_mismatch(model, dict[key]) catch err
                @warn "analyze failed" ds.path tp cell exception = err
                continue
            end
            push!(rows, merge((dataset = ds.path, cell = cell, timepoint = tp, index = i), res))
        end
    end
    return rows
end

function summarize(r, path)
    println("\n== $path ($(length(r)) rows)")
    m = filter(x -> x.mismatch, r); ok = filter(x -> !x.mismatch, r)
    println("  mismatched timepoints: ", length(m), " ", [x.timepoint for x in m])
    if !isempty(m)
        med(f, v) = round(median(f.(v)); digits = 2)
        println("  ratio d_c/R at reference position:  mismatched median ", med(x -> x.ratio_ref, m),
                "   OK median ", isempty(ok) ? NaN : med(x -> x.ratio_ref, ok))
        println("  ratio d_c/R at chosen position:     mismatched median ", med(x -> x.ratio_chosen, m))
        println("  ef_used: mismatched ", sort(collect(Dict(e => count(x -> x.ef_used == e, m) for e in unique(getproperty.(m, :ef_used))))),
                "   OK ", sort(collect(Dict(e => count(x -> x.ef_used == e, ok) for e in unique(getproperty.(ok, :ef_used))))))
        println("  unbounded nearest == chosen (|dt|<0.01): ", count(x -> abs(x.t_unbounded - x.t_chosen) < 0.01, m), "/", length(m),
                "   unbounded nearest == reference: ", count(x -> abs(x.t_unbounded - x.t_ref) < 0.05, m), "/", length(m))
        println("  fold gap (Euclid vox / arc vox), median: ", med(x -> x.fold_gap_vox, m), " / ", med(x -> x.fold_arc_gap_vox, m))
        println("  AP error dz (um) median |dz|: ", round(median(abs.(getproperty.(m, :dz_vox))) * voxel_size; digits = 1),
                "  max: ", round(maximum(abs.(getproperty.(m, :dz_vox))) * voxel_size; digits = 1))
        println("  LR side changes when forced: ", count(x -> x.side_default != x.side_forced, m), "/", length(m),
                "   forced side=L (all rows): ", count(x -> x.side_forced == "L", r), "/", length(r))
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
    out = joinpath(out_dir, "ribl_central_mismatch_" * format(now(), "yyyy_mm_dd_HHMMSS") * ".csv")
    CSV.write(out, DataFrame(all_rows))
    @info "Wrote" out rows = length(all_rows)
    for p in unique(getproperty.(all_rows, :dataset))
        summarize(filter(x -> x.dataset == p, all_rows), p)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    main()
end
