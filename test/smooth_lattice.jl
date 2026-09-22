# Tests for smooth_lattice / smooth_lattice_from_file: smoothing the
# seam-cell lattice extracted from avg_models, standalone from the rest of
# the annotation-averaging pipeline.

using ShroffCelegansModels.HDF5

@testset "smooth_lattice smooths the seam-cell lattice from avg_models" begin
    lattice = joinpath(@__DIR__, "fixtures", "lattice.csv")
    model = ShroffCelegansModels.build_celegans_model(lattice)
    # Real avg_models always go through `average(...; n_upsample = 2)`
    # (see `demo_averaging/get_avg_models.jl`) — `seam_cell_pts` downsamples
    # by the matching factor of 4, so a model must be built the same way for
    # the seam-cell/name counts to line up.
    avg_model = ShroffCelegansModels.average([model, model]; n_upsample = 2)
    avg_models = [avg_model, avg_model, avg_model]

    smoothed = ShroffCelegansModels.smooth_lattice(avg_models)
    @test haskey(smoothed, "seam_cells")
    seam_cells = smoothed["seam_cells"]
    @test length(seam_cells.annotations) == length(avg_model.names)
    @test length(seam_cells.positions) == length(avg_models)
    @test all(p -> length(p) == length(seam_cells.annotations), seam_cells.positions)

    mktempdir() do dir
        avg_models_h5 = joinpath(dir, "avg_models_n3.h5")
        ShroffCelegansModels.save_avg_models(avg_models_h5, avg_models)

        out = ShroffCelegansModels.smooth_lattice_from_file(
            avg_models_h5;
            smooth_factor_r = 0.1,
            smooth_factor_θ = 0.1,
            smooth_factor_z = 0.1,
        )
        @test isfile(out)
        @test occursin("_smoothed_r010_theta010_z010", out)

        h5open(out, "r") do h5f
            @test haskey(h5f, "seam_cells")
            @test read(h5f["seam_cells"]["annotations"]) == seam_cells.annotations
            @test length(filter(startswith("timepoint_"), keys(h5f["seam_cells"]))) == length(avg_models)
        end
    end
end
