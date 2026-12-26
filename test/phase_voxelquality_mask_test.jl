using Statistics: median

@test Options().phase_mask == :voxelquality
@test Options(phase_mask=:robustmask).phase_mask == :robustmask

# lower weighted median, not interpolated
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0, 4.0, 5.0], ones(5)) == median([1, 2, 3, 4, 5])
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0, 4.0], ones(4)) == 2.0
@test CLEARSWI.weighted_median([3.0, 1.0, 2.0], [4.0, 1.0, 1.0]) == 3.0
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0], [10.0, 1.0, 1.0]) == 1.0
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0, 4.0], zeros(4)) == median([1, 2, 3, 4])

data_path = CLEARSWI.dir("test", "data", "small")
TEs = [4, 8, 12]
mag_nii = readmag("$data_path/Mag.nii")
hdr = mag_nii.header
phase_nii = readphase("$data_path/Phase.nii")
data = Data(mag_nii, phase_nii, hdr, TEs)

mask_vq, w_vq = CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality))
@test eltype(mask_vq) == Bool
@test size(mask_vq) == size(mag_nii)[1:3]
@test size(w_vq) == size(mask_vq)
@test all(0 .<= w_vq .<= 1)
@test any(0 .< w_vq .< 1)

mask_rm, w_rm = CLEARSWI.getphasemask(data, Options(phase_mask=:robustmask))
@test eltype(mask_rm) == Bool
@test w_rm == Float64.(mask_rm)

@test_throws ErrorException CLEARSWI.getphasemask(data, Options(phase_mask=:unknown))

swi_vq = calculateSWI(data, Options(phase_unwrap=:laplacian, phase_mask=:voxelquality))
swi_rm = calculateSWI(data, Options(phase_unwrap=:laplacian, phase_mask=:robustmask))
@test all(isfinite, swi_vq)
@test all(isfinite, swi_rm)
@test size(swi_vq) == size(swi_rm)
@test swi_vq != swi_rm

# a noise slice has lines without mask voxels
phase_noise = copy(Float32.(phase_nii))
noise_slice = view(phase_noise, :, :, size(phase_noise, 3), :)
noise_slice .= reshape(Float32.(2pi .* mod.(43758.5453 .* sin.(12.9898 .* (1:length(noise_slice))), 1) .- pi), size(noise_slice))
data_noise = Data(Float32.(mag_nii), phase_noise, hdr, TEs)
@test all(isfinite, calculateSWI(data_noise, Options(phase_unwrap=:romeo, phase_mask=:voxelquality)))

# the phase mask can be calculated from the saved viewer inputs
readout(dir, name) = Float64.(CLEARSWI.MriResearchTools.niread(joinpath(dir, "$name.nii")))
for pm in (:voxelquality, :robustmask)
    vd, ws = mktempdir(), mktempdir()
    calculateSWI(data_noise, Options(phase_unwrap=:romeo, phase_mask=pm, viewer_dir=vd, writesteps=ws))
    field = readout(vd, "filtered_phase")
    @test all(isfinite, field)
    weights = readout(vd, "voxelquality")
    estimator_mask = readout(vd, "estimator_mask") .> 0
    recomputed = CLEARSWI.createphasemask!(field, estimator_mask, :tanh, Options().phase_scaling_strength; weights)
    @test recomputed ≈ readout(ws, "swiphase") rtol=1e-5
end

# more than half of the weight at zero phase leaves no scale for the tanh
for type in (:tanh, :negativetanh, :symmetrictanh)
    @test_throws "cannot be scaled" CLEARSWI.createphasemask!([0.0, 0.0, 0.0, 1.0], trues(4), type, 4)
    @test all(isfinite, CLEARSWI.createphasemask!([0.0, 1.0, 1.0, 1.0], trues(4), type, 4))
end
