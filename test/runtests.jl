using CLEARSWI
using TestItemRunner

# exclude repo copies nested in the package folder (e.g. .claude/worktrees) from test discovery;
# matched relative to the package root, so a checkout that itself lives in such a folder still runs
const PKGROOT = dirname(@__DIR__)
@run_package_tests filter=ti->!occursin(".claude", relpath(ti.filename, PKGROOT))

@testitem "CLEARSWI.jl" begin
    using Statistics
    @testset "Utils Tests" begin include("utility_test.jl") end
    @testset "Functions Test" begin include("functions_test.jl") end
    @testset "With FFTW Test" begin include("fftw_test.jl") end
end

@testitem "Phase unwrap kernel" begin
    include("phase_unwrap_kernel_test.jl")
end

@testitem "Phase voxelquality mask" begin
    include("phase_voxelquality_mask_test.jl")
end

@testitem "Phase scaling symmetric tanh" begin
    include("phase_scaling_symmetric_test.jl")
end

@testitem "Phase mask smooth dims" begin
    include("phase_mask_smooth_dims_test.jl")
end

@testitem "ClearswiApp.jl" begin
    include("ClearswiApp.jl")
end

@testitem "QSM" begin
    include("qsm_tgv.jl")
end

## print version to verify
println()
clearswi_main(["--version"])

@testitem "Aqua" begin
    using Aqua
    Aqua.test_all(CLEARSWI)
end
