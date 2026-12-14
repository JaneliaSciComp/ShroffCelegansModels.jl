# Comma-stage head/tail watershed and midline of the late pretwitch embryo, as natural cubic
# B-splines. The watershed surface separates space associated with the head from space
# associated with the tail and runs out to the eggshell.
#
#   julia +1.12 --project=web scripts/pretwitch_comma_cleft.jl [minutes...]      # default 350 365 380
#
# Inputs: ryan_data pretwitch coordinates and pretwitch_ap_rank/pretwitch_cell_colors.csv
# (early posttwitch AP percentile per pretwitch lineage, from pretwitch_ap_rank_export.jl).
#
# Env:
#   CLEFT_SPLIT   head/tail split: "bend" (default) puts it at the bend apex, so the tail is the
#                 part that has folded back and the watershed runs through the middle of the fold;
#                 or a posttwitch AP percentile such as 0.5 (outputs get a _split<value> suffix)
#   CLEFT_SIGMA   kernel width in µm for the head/tail association field (default 3.0)
#   CLEFT_LAMBDA  midline smoothing (default 2e-3)
#   CLEFT_OUT     output dir (default pretwitch_ap_rank/)
#
# Construction (µm, centered on the all-frame centroid, image y flipped):
#  1. Midline m(p): natural cubic smoothing spline (BSplineKit.fit, BSplineOrder(4), Natural())
#     of each coordinate of the colored cells against posttwitch AP percentile p ∈ [0,1]
#     (0 = head). It follows the body around the fold.
#  2. Fold plane: PCA of the midline; n = its normal (≈ LR).
#  3. Eggshell: ellipsoid from PCA of all nuclei from 300 MPFC on; semi-axes = the 99.9th
#     percentile extent along each axis + 1.5 µm.
#  4. Head nuclei: p < p*. Tail nuclei: p ≥ p*. Default p* = bend apex p_b (midline point
#     farthest from the head).
#  5. Association field f(x) = log ρ_tail(x) − log ρ_head(x), ρ a Gaussian kernel density of that
#     group's nuclei, computed by log-sum-exp so it stays defined in empty space (there f = 0 is
#     the bisector between the nearest head and tail nuclei). f > 0: closer to the tail.
#  6. Watershed: the level set f = 0 inside the eggshell. For lateral offsets v_j ∈ [-1, 1]
#     (along n) take the f = 0 contour in that slab, clipped to the shell, resampled by arc
#     length u ∈ [0, 1] (both ends on the shell). Manifold S(u, v): tensor-product natural cubic
#     smoothing splines along u and across v.

using CairoMakie, Printf, LinearAlgebra, Statistics
using ShroffCelegansModels: CSV
using ShroffCelegansModels.BSplineKit: BSplineKit, BSplineOrder, Natural
using DataFrames
const Contours = CairoMakie.Makie.Contours

const ROOT = normpath(joinpath(@__DIR__, ".."))
const VOXEL_UM = 0.1625
const OFFSET = 20
minutes = isempty(ARGS) ? [350, 365, 380] : parse.(Int, ARGS)
split_arg = get(ENV, "CLEFT_SPLIT", "bend")
const TAG = split_arg == "bend" ? "" : "_split$(split_arg)"
σ = parse(Float64, get(ENV, "CLEFT_SIGMA", "3.0"))
λ = parse(Float64, get(ENV, "CLEFT_LAMBDA", "2e-3"))
out_dir = get(ENV, "CLEFT_OUT", joinpath(ROOT, "pretwitch_ap_rank"))
mkpath(out_dir)

const HEAD = colorant"#2370cd"; const TAIL = colorant"#dc3c3d"
const DIVERGING = cgrad([HEAD, colorant"#efefef", TAIL])

pre = CSV.read(joinpath(ROOT, "ryan_data", "final_20251205_pre-twitch_coords.csv"), DataFrame)
pre.cell = String.(strip.(pre.cell))
cc = CSV.read(joinpath(ROOT, "pretwitch_ap_rank", "pretwitch_cell_colors.csv"), DataFrame)
pct = Dict(r.lineage_name => r.mean_percentile for r in eachrow(cc))
cx, cy, cz = (mean(pre[!, a]) for a in (:x, :y, :z))
pos(r) = Point3f((r.x - cx) * VOXEL_UM, -(r.y - cy) * VOXEL_UM, (r.z - cz) * VOXEL_UM)

# eggshell ellipsoid (fixed over time)
const SHELL = let Q = pos.(eachrow(pre[pre.time .>= 300 - OFFSET, :]))
    A = reduce(hcat, Q); c = vec(mean(A, dims = 2)); F = svd(A .- c)
    R = F.U; ax = [quantile(abs.(R[:, i]' * (A .- c))[:], 0.999) + 1.5 for i in 1:3]
    (c = Point3f(c...), R = R, ax = ax)
end
inshell(x) = sum(abs2, (SHELL.R' * (x - SHELL.c)) ./ SHELL.ax) <= 1

# natural cubic smoothing spline of Point3 data vs a strictly increasing parameter
function smooth3(t, P, λ)
    S = [BSplineKit.fit(BSplineOrder(4), t, getindex.(P, k), λ, Natural()) for k in 1:3]
    s -> Point3f(S[1](s), S[2](s), S[3](s))
end

# log Gaussian kernel density (log-sum-exp; finite far from all nuclei)
function logkde(x, S)
    m = -Inf; acc = 0.0
    for s in S
        e = -sum(abs2, x - s) / (2σ^2)
        if e > m; acc = acc * exp(m - e) + 1; m = e else acc += exp(e - m) end
    end
    m + log(acc)
end

# longest run of consecutive contour vertices inside the shell
function longest_inside_run(lines, inside)
    best = Point2f[]
    for l in lines
        run = Point2f[]
        for q in l
            if inside(q); push!(run, q)
            else; length(run) > length(best) && (best = run); run = Point2f[]
            end
        end
        length(run) > length(best) && (best = run)
    end
    best
end

function resample(c::Vector{Point2f}, K)
    s = vcat(0.0, cumsum(norm.(diff(c)))); s ./= s[end]
    map(range(0, 1, K)) do t
        i = clamp(searchsortedlast(s, t), 1, length(c) - 1)
        f = (t - s[i]) / max(s[i+1] - s[i], 1e-9)
        c[i] + f * (c[i+1] - c[i])
    end
end

function build(T)
    g = pre[pre.time .== T - OFFSET, :]
    P = pos.(eachrow(g))
    p = [get(pct, c, missing) for c in g.cell]
    k = .!ismissing.(p)
    Pc, pc = P[k], Float64.(p[k])
    o = sortperm(pc); Pc, pc = Pc[o], pc[o]
    keep = vcat(true, diff(pc) .> 0)          # fit needs strictly increasing p
    Pc, pc = Pc[keep], pc[keep]
    pc = (pc .- pc[1]) ./ (pc[end] - pc[1])
    mid = smooth3(pc, Pc, λ)
    ps = range(0, 1, 401); M = mid.(ps)

    # fold frame
    Mm = reduce(hcat, M); μv = vec(mean(Mm, dims = 2)); F = svd(Mm .- μv)
    μ = Point3f(μv...); e1, e2 = Vec3f(F.U[:, 1]), Vec3f(F.U[:, 2])
    dot(M[1] - μ, e1) < 0 && (e1 = -e1)       # head on +e1
    n = normalize(cross(e1, e2)); e2 = normalize(cross(n, e1))
    from3(a, b, c) = μ + a * e1 + b * e2 + c * n

    ib = argmax([norm(m - M[1]) for m in M]); pb = ps[ib]
    pstar = split_arg == "bend" ? pb : parse(Float64, split_arg)
    labeled = findall(k)
    H = [P[i] for i in labeled if p[i] < pstar]
    Tl = [P[i] for i in labeled if p[i] >= pstar]
    f(x) = logkde(x, Tl) - logkde(x, H)

    # leave-one-out check: does each labeled nucleus land on its own side?
    hit_h = mean(logkde(P[i], Tl) - logkde(P[i], filter(!=(P[i]), H)) < 0 for i in labeled if p[i] < pstar)
    hit_t = mean(logkde(P[i], filter(!=(P[i]), Tl)) - logkde(P[i], H) > 0 for i in labeled if p[i] >= pstar)

    # slab grid covering the shell in fold coordinates
    corners = [SHELL.c + SHELL.R * (s .* SHELL.ax) for s in Iterators.product((-1, 1), (-1, 1), (-1, 1))]
    pr(v) = extrema(dot(q - μ, v) for q in vec(corners))
    e1r = range(pr(e1)..., step = 0.5); e2r = range(pr(e2)..., step = 0.5)
    W = quantile(abs.([dot(q - μ, n) for q in P]), 0.9)

    J, K = 9, 31
    vs = Float64[]; curves = Vector{Vector{Point3f}}(); mid_field = nothing; dref = nothing
    for v in range(-1, 1, J)
        ℓ = 0.9 * v * W
        Z = [f(from3(a, b, ℓ)) for a in e1r, b in e2r]
        v == 0 && (mid_field = (Z = Z, mask = [inshell(from3(a, b, ℓ)) for a in e1r, b in e2r]))
        lines = [Point2f.(Contours.coordinates(l)...) for l in Contours.lines(Contours.contour(e1r, e2r, Z, 0.0))]
        c = longest_inside_run(lines, q -> inshell(from3(q[1], q[2], ℓ)))
        length(c) < 8 && continue
        d = c[end] - c[1]                     # consistent direction across slabs
        dref === nothing && (dref = dot(d, Vec2f(0, 1)) >= 0 ? d : -d)
        dot(d, dref) < 0 && reverse!(c)
        push!(vs, v); push!(curves, [from3(q[1], q[2], ℓ) for q in resample(c, K)])
    end
    res = (; T, P, p, k, mid, ps, M, μ, e1, e2, n, pb, pstar, hit_h, hit_t, e1r, e2r, mid_field, surf = nothing)
    if length(vs) < 4
        @printf "%d min: watershed contour found in only %d slabs\n" T length(vs)
        return res
    end
    us = collect(range(0, 1, K))
    λu, λv = 1e-3, 0.2
    rows = [smooth3(us, c, λu) for c in curves]
    S(uu, vv) = smooth3(vs, [r(uu) for r in rows], λv)(vv)
    ends = [(inshell(c[1] + 0.8 * normalize(c[1] - c[2])), inshell(c[end] + 0.8 * normalize(c[end] - c[end-1]))) for c in curves]
    @printf "%d min: split p* = %.2f (bend at p = %.2f); leave-one-out: %.0f%% of head and %.0f%% of tail nuclei on their own side; %d slabs, %d/%d contour ends at the shell\n" T pstar pb 100hit_h 100hit_t length(vs) count(!, Iterators.flatten(ends)) 2length(ends)
    return merge(res, (; surf = S, vs = (minimum(vs), maximum(vs))))
end

function draw(r)
    to2(q) = Point2f(dot(q - r.μ, r.e1), dot(q - r.μ, r.e2))
    to3(q) = Point3f(dot(q - r.μ, r.e1), dot(q - r.μ, r.e2), dot(q - r.μ, r.n))
    side = [ismissing(x) ? :none : x < r.pstar ? :head : :tail for x in r.p]
    fig = Figure(size = (1800, 860), fontsize = 18)
    Label(fig[0, 1:2], @sprintf("Head/tail watershed and midline at %d min post first cleavage (tail = posttwitch AP percentile ≥ %.2f%s)", r.T, r.pstar, split_arg == "bend" ? ", the folded-back part" : ""),
          fontsize = 24, font = :bold, halign = :left, tellwidth = false)

    ax = Axis3(fig[1, 1]; aspect = :data, azimuth = -π / 2 + 0.35, elevation = 0.75,
               title = "3D in fold-plane coordinates (µm)", xlabel = "e1 (toward head)", ylabel = "e2",
               zlabel = "n (≈ LR)", protrusions = 40)
    # eggshell wireframe
    for θ in range(0, π, 7)[2:end-1], φs in (range(0, 2π, 80),)
        lines!(ax, [to3(SHELL.c + SHELL.R * (SHELL.ax .* [cos(θ), sin(θ) * cos(φ), sin(θ) * sin(φ)])) for φ in φs]; color = (:gray50, 0.35), linewidth = 0.8)
    end
    for (s, c, ms) in ((:none, (:gray60, 0.3), 5), (:head, (HEAD, 0.6), 8), (:tail, (TAIL, 0.6), 8))
        scatter!(ax, to3.(r.P[side .== s]); color = c, markersize = ms)
    end
    if r.surf !== nothing
        U = range(0, 1, 50); V = range(r.vs..., 15)
        X = [to3(r.surf(a, b)) for a in U, b in V]
        surface!(ax, getindex.(X, 1), getindex.(X, 2), getindex.(X, 3); color = fill(1.0, size(X)),
                 colormap = fill(RGBAf(0.15, 0.15, 0.15, 0.45), 2), shading = NoShading)
        for b in V[1:2:end]; lines!(ax, [to3(r.surf(a, b)) for a in U]; color = (:black, 0.5), linewidth = 0.8); end
        for a in U[1:5:end]; lines!(ax, [to3(r.surf(a, b)) for b in V]; color = (:black, 0.5), linewidth = 0.8); end
    end
    lines!(ax, to3.(r.M); color = :white, linewidth = 6)
    lines!(ax, to3.(r.M); color = :black, linewidth = 2.5, linestyle = :dash)
    scatter!(ax, to3.([r.M[1], r.M[end]]); color = [:white, :black], strokecolor = :black, strokewidth = 2, markersize = 16)

    ax2 = Axis(fig[1, 2]; aspect = DataAspect(), title = "Mid-plane association, log ρ_tail − log ρ_head",
               xlabel = "e1 (µm, toward head)", ylabel = "e2 (µm)")
    Z = copy(r.mid_field.Z); Z[.!r.mid_field.mask] .= NaN
    hm = heatmap!(ax2, r.e1r, r.e2r, Z; colormap = DIVERGING, colorrange = (-6, 6), nan_color = :white)
    contour!(ax2, r.e1r, r.e2r, Float64.(r.mid_field.mask); levels = [0.5], color = :gray40, linewidth = 1.5)
    slab = [abs(dot(q - r.μ, r.n)) < 3 for q in r.P]
    for (s, c) in ((:head, HEAD), (:tail, TAIL))
        scatter!(ax2, to2.(r.P[(side .== s) .& slab]); color = c, strokecolor = :white, strokewidth = 0.8, markersize = 7)
    end
    if r.surf !== nothing
        U = range(0, 1, 150)
        lines!(ax2, [to2(r.surf(a, 0)) for a in U]; color = :white, linewidth = 9)
        lines!(ax2, [to2(r.surf(a, 0)) for a in U]; color = :black, linewidth = 5, label = "watershed S(u, 0)")
    end
    lines!(ax2, to2.(r.M); color = :white, linewidth = 6)
    lines!(ax2, to2.(r.M); color = :black, linewidth = 2.5, linestyle = :dash, label = "midline m(p)")
    scatter!(ax2, [to2(r.M[1])]; color = :white, strokecolor = :black, strokewidth = 2, markersize = 16, label = "head end p = 0")
    scatter!(ax2, [to2(r.M[end])]; color = :black, markersize = 16, label = "tail end p = 1")
    axislegend(ax2; position = :lb, framevisible = true, backgroundcolor = (:white, 0.85), labelsize = 15)
    Colorbar(fig[2, 2], hm; vertical = false, flipaxis = false, height = 12, width = Relative(0.8),
             label = "← head-associated space        tail-associated space →")
    Label(fig[2, 1], @sprintf("Nuclei: blue = head (AP percentile < %.2f), red = tail, gray = no annotated descendant.\nGray outline = eggshell ellipsoid. Leave-one-out: %.0f%% of head and %.0f%% of tail nuclei fall on their own side.",
          r.pstar, 100r.hit_h, 100r.hit_t); halign = :left, tellwidth = false, fontsize = 16)
    colsize!(fig.layout, 1, Relative(0.45)); colgap!(fig.layout, 1, 70)
    f = joinpath(out_dir, "comma_cleft_$(r.T)min$(TAG).png"); save(f, fig; px_per_unit = 1); println("wrote ", f)

    CSV.write(joinpath(out_dir, "midline_$(r.T)min.csv"),
              DataFrame(p = collect(r.ps), x = getindex.(r.M, 1), y = getindex.(r.M, 2), z = getindex.(r.M, 3)))
    if r.surf !== nothing
        U = range(0, 1, 41); V = range(r.vs..., 11)
        CSV.write(joinpath(out_dir, "watershed_surface_$(r.T)min$(TAG).csv"),
                  DataFrame([(u = a, v = b, x = s[1], y = s[2], z = s[3]) for a in U for b in V for s in (r.surf(a, b),)]))
    end
end

for T in minutes
    draw(build(T))
end
