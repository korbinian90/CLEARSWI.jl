using QuantitativeSusceptibilityMappingTGV

original_path = abspath(".")
p = CLEARSWI.dir("test", "data", "small")
tmpdir = mktempdir()
cd(tmpdir)

phasefile_me = joinpath(p, "Phase.nii")
phasefile_me_nan = joinpath(p, "phase_with_nan.nii")
magfile_me = joinpath(p, "Mag.nii")
tmpdir = mktempdir()
phasefile_1eco = joinpath(tmpdir, "Phase.nii")
magfile_1eco = joinpath(tmpdir, "Mag.nii")
phasefile_1arreco = joinpath(tmpdir, "Phase.nii")
magfile_1arreco = joinpath(tmpdir, "Mag.nii")
magfile_me_nan_size = joinpath(tmpdir, "mag_nan_size.nii")
maskfile = joinpath(tmpdir, "Mask.nii")
savenii(readmag(magfile_me)[:,:,:,1] |> I -> I .> CLEARSWI.MriResearchTools.median(I), maskfile)
savenii(readphase(phasefile_me)[:,:,:,1], phasefile_1eco)
savenii(readmag(magfile_me)[:,:,:,1], magfile_1eco)
savenii(readphase(phasefile_me)[:,:,:,[1]], phasefile_1arreco)
savenii(readmag(magfile_me)[:,:,:,[1]], magfile_1arreco)
savenii(ones(size(readphase(phasefile_me_nan))), magfile_me_nan_size)

function test_clearswi(args)
    folder = tempname()
    args = [args..., "-o", folder]
    try
        msg = clearswi_main(args)
        @test msg == 0
        @test isfile(joinpath(folder, "clearswi.nii"))
    catch e
        println(args)
        println(sprint(showerror, e, catch_backtrace()))
        @test "test failed" == "with error" # signal a failed test
    end
end

configurations_se(pf, mf) = configurations_se(["-p", pf, "-m", mf])
configurations_se(pm) = [
    [pm...],
    # [pm..., "--qsm"],
    [pm..., "--mag-combine", "SNR"],
    [pm..., "--mag-combine", "average"],
    [pm..., "--mag-combine", "echo", "2"],
    [pm..., "--mag-combine", "SE", "2.4"],
    [pm..., "--mag-sensitivity-correction", "off"],
    [pm..., "--mag-sensitivity-correction", pm[4]],
    [pm..., "--mag-softplus-scaling", "off"],
    [pm..., "--unwrapping-algorithm", "romeo"],
    #[pm..., "--unwrapping-algorithm", "laplacianslice"], # laplacianslice currently unstable
    [pm..., "--filter-size", "[2,2,3]"],
    [pm..., "--phase-scaling-type", "negativetanh"],
    [pm..., "--phase-scaling-type", "positive"],
    [pm..., "--phase-scaling-type", "negative"],
    [pm..., "--phase-scaling-type", "triangular"],
    [pm..., "--phase-scaling-strength", "1"],
    [pm..., "--phase-scaling-strength", "10"],
    [pm..., "--phase-mask-relaxation", "balanced"],
    [pm..., "-N"],
    [pm..., "--no-phase-rescale"],
    [pm..., "--writesteps", tmpdir],
    [pm..., "--mip-slices", "3"],
]
configurations_me(phasefile_me, magfile_me) = configurations_me(["-p", phasefile_me, "-m", magfile_me])
configurations_me(pm) = [
    [pm..., "-e", "1:2", "-t", "[2,4]"], # giving two echo times for two echoes used out of three
    [pm..., "-e", "[1,3]", "-t", "[2,4,6]"], # giving three echo times for two echoes used out of three
    [pm..., "-e", "[1", "3]", "-t", "[2,4,6]"],
    [pm..., "-t", "[2,4,6]"],
    [pm..., "-t", "2:2:6"],
    [pm..., "-t", "[2.1,4.2,6.3]"],
    # [pm..., "-t", "[2.1,4.2,6.3]", "--qsm"],
]

files = [(phasefile_1eco, magfile_1eco), (phasefile_1arreco, magfile_1arreco), (phasefile_1eco, magfile_1arreco), (phasefile_1arreco, magfile_1eco)]
for (pf, mf) in files, args in configurations_se(pf, mf)
    test_clearswi(args)
end
for args in configurations_me(phasefile_me, magfile_me)
    test_clearswi(args)
end
for args in configurations_se(["-p", phasefile_me, "-m", magfile_me, "-t", "[2,4,6]"])
    test_clearswi(args)
end

test_clearswi(["-p", phasefile_1eco, "-m", magfile_1eco, "-t", "5"])
#test_clearswi(["-p", phasefile_me_nan, "-m", magfile_me_nan_size, "-t", "[2,4]"])
test_clearswi(["--qsm-input", phasefile_1eco, "-m", magfile_1eco])
test_clearswi(["--qsm-input", phasefile_1arreco, "-m", magfile_1arreco, "-t", "5"])

# the saved version is the package version
let folder = tempname()
    @test clearswi_main(["-p", phasefile_me, "-m", magfile_me, "-t", "[2,4,6]", "-o", folder]) == 0
    settings = read(joinpath(folder, "settings_clearswi.txt"), String)
    @test occursin("CLEARSWI: $(pkgversion(CLEARSWI))", settings)
end

# --writesteps also saves the inputs for the viewer, with the same settings record as the options
for (args, changed) in (
        (String[], (;)),
        (["--phase-scaling-strength", ".04"], (; phase_scaling_strength=0.04f0)),
        (["--phase-scaling-strength", "4e-2"], (; phase_scaling_strength=0.04f0)),
        (["--phase-mask-relaxation", "strong"], (; phase_mask_relaxation=:strong)),
    )
    folder, steps = tempname(), tempname()
    @test clearswi_main(["-p", phasefile_me, "-m", magfile_me, "-t", "[2,4,6]", "-o", folder, "--writesteps", steps, args...]) == 0
    for name in ("aspireM", "combined_mag", "sensitivity_corrected_mag", "filtered_phase", "voxelquality", "estimator_mask")
        @test isfile(joinpath(folder, "$name.nii"))
    end
    @test isfile(joinpath(folder, "citations_swi.txt"))
    @test isfile(joinpath(folder, "relaxation_weight.nii")) == haskey(changed, :phase_mask_relaxation)
    mktempdir() do reference
        saveconfiguration(Options(; changed..., writesteps=steps, viewer_dir=folder), reference)
        @test read(joinpath(folder, "settings_swi.txt"), String) == read(joinpath(reference, "settings_swi.txt"), String)
        @test read(joinpath(folder, "citations_swi.txt"), String) == read(joinpath(reference, "citations_swi.txt"), String)
    end
end

err = try
    clearswi_main(["-p", phasefile_me, "-m", magfile_me, "-e", "[1,9]", "-t", "[2,4,6]", "-o", tempname()])
    nothing
catch e
    e
end
@test err isa ErrorException
@test_throws ErrorException clearswi_main(["-p", phasefile_me, "-m", magfile_me, "-t", "[2,4,6]", "-o", tempname(), "--phase-mask-relaxation", "unknown"])
@test occursin("echoes=[1,9]: specified echo out of range! Number of echoes is 3", sprint(showerror, err))

me = ["-p", phasefile_me, "-m", magfile_me, "-t", "[2,4,6]"]

# a wrong command line is reported through the return value
@test redirect_stderr(() -> clearswi_main(["--bogus"]), devnull) == 1
test_clearswi([me..., "--unwrapping", "romeo"]) # a unique prefix, as ArgParse accepted
test_clearswi([me..., "--fix-ge-phase"])

plain, out = tempname(), joinpath(tempname(), "swi.nii.gz")
@test clearswi_main([me..., "-o", plain]) == 0
@test clearswi_main([me..., "-o", out]) == 0
@test Float32.(readmag(out)) == Float32.(readmag(joinpath(plain, "clearswi.nii")))

# a sensitivity map from a file divides the combined magnitude
sensfile = joinpath(tmpdir, "sens.nii")
savenii(fill(2f0, size(readmag(magfile_me))[1:3]), sensfile)
off, fromfile = tempname(), tempname()
@test clearswi_main([me..., "--mag-sensitivity-correction", "off", "--mag-softplus-scaling", "off", "-o", off]) == 0
@test clearswi_main([me..., "--mag-sensitivity-correction", sensfile, "--mag-softplus-scaling", "off", "-o", fromfile]) == 0
@test Float32.(readmag(joinpath(fromfile, "clearswi.nii"))) ≈ Float32.(readmag(joinpath(off, "clearswi.nii"))) ./ 2
@test occursin(sensfile, read(joinpath(fromfile, "settings_clearswi.txt"), String))

# a value after SNR or average is not silently dropped
@test_throws ErrorException clearswi_main([me..., "--mag-combine", "average", "3", "-o", tempname()])

# mip.nii places each slab at the centre of the slices it covers
let folder = tempname(), getaffine = CLEARSWI.MriResearchTools.NIfTI.getaffine
    clearswi_main(["-p", phasefile_me, "-m", magfile_me, "-t", "[2,4,6]", "--mip-slices", "3", "-o", folder])
    A, Am = getaffine(readmag(magfile_me).header), getaffine(readmag(joinpath(folder, "mip.nii")).header)
    @test Am * [1, 1, 1, 1] ≈ A * [1, 1, 2, 1]
end

## TODO: Test error and warning messages

cd(original_path)
GC.gc()
rm(tmpdir, recursive=true)
