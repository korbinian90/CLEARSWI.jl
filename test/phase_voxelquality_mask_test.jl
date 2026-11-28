# Voxelquality masking: getphasemask(data, options) -> (mask, weights).
#   * :robustmask (default): magnitude robustmask(mag[echo1]), weights = nothing,
#     i.e. the phase outside the mask is zeroed and the tanh scale is the plain median.
#   * :voxelquality: the ROMEO voxel quality map (weights=:romeo6) is
#     smoothed with a 2 mm gaussian and thresholded (> 0.4) for the binary mask;
#     the unsmoothed map, clamped to [0,1], is returned as continuous weights.
# The weights drive the voxelquality-weighted median (weighted_median) that sets
# the tanh scale in createphasemask!, so low-quality voxels (veins, brain edge,
# out-of-brain) are softly down-weighted instead of hard-thresholded.
# The bundled fixture is used for the return contract and the run-through.

using Statistics: median

# --- Options default + round-trip -----------------------------------------
@test Options().phase_mask == :robustmask
@test Options(phase_mask=:voxelquality).phase_mask == :voxelquality

# --- weighted_median unit tests --------------------------------------------
# weighted_median is the *lower* weighted median: it returns an actual element
# (the value where the cumulative weight first reaches half the total), not an
# interpolated midpoint, so it equals Statistics.median only for odd n.
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0, 4.0, 5.0], ones(5)) == median([1, 2, 3, 4, 5])  # odd n, equal weights
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0, 4.0], ones(4)) == 2.0   # even n -> lower median, not the 2.5 midpoint
@test CLEARSWI.weighted_median([3.0, 1.0, 2.0], [4.0, 1.0, 1.0]) == 3.0  # heaviest weight wins; sort keeps value/weight pairing
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0], [10.0, 1.0, 1.0]) == 1.0
@test CLEARSWI.weighted_median([1.0, 2.0, 3.0, 4.0], zeros(4)) == median([1, 2, 3, 4])  # zero total weight -> unweighted median

# --- getphasemask return contract on the fixture ----------------------------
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
@test all(0 .<= w_vq .<= 1)                  # continuous weights, clamped to [0,1]
@test any(0 .< w_vq .< 1)

mask_rm, w_rm = CLEARSWI.getphasemask(data, Options(phase_mask=:robustmask))
@test eltype(mask_rm) == Bool
@test w_rm === nothing                       # plain masked tanh scale for :robustmask

@test_throws ErrorException CLEARSWI.getphasemask(data, Options(phase_mask=:unknown))

# --- full pipeline runs for both settings -----------------------------------
swi_vq = calculateSWI(data, Options(phase_unwrap=:laplacian, phase_mask=:voxelquality))
swi_rm = calculateSWI(data, Options(phase_unwrap=:laplacian, phase_mask=:robustmask))
@test all(isfinite, swi_vq)
@test all(isfinite, swi_rm)
@test size(swi_vq) == size(swi_rm)
@test swi_vq != swi_rm                       # the mask choice must affect the result

# --- a noise slice leaves lines without mask voxels; the SWI must stay finite --
phase_noise = copy(Float32.(phase_nii))
noise_slice = view(phase_noise, :, :, size(phase_noise, 3), :)
noise_slice .= reshape(Float32.(2pi .* mod.(43758.5453 .* sin.(12.9898 .* (1:length(noise_slice))), 1) .- pi), size(noise_slice))
data_noise = Data(Float32.(mag_nii), phase_noise, hdr, TEs)
@test all(isfinite, calculateSWI(data_noise, Options(phase_unwrap=:romeo, phase_mask=:voxelquality)))

# --- viewer_dir: the exports reproduce the pipeline's phase mask ------------
readout(dir, name) = Float64.(CLEARSWI.MriResearchTools.niread(joinpath(dir, "$name.nii")))
for pm in (:voxelquality, :robustmask)
    vd, ws = mktempdir(), mktempdir()
    calculateSWI(data_noise, Options(phase_unwrap=:romeo, phase_mask=pm, viewer_dir=vd, writesteps=ws))
    field = readout(vd, "filtered_phase")
    pm == :voxelquality && @test all(isfinite, field)   # :robustmask zeroes outside the mask itself
    @test isfile(joinpath(vd, "voxelquality.nii")) == (pm == :voxelquality)
    weights = pm == :voxelquality ? readout(vd, "voxelquality") : nothing
    estimator_mask = readout(vd, "estimator_mask") .> 0
    recomputed = CLEARSWI.createphasemask!(field, estimator_mask, :tanh, Options().phase_scaling_strength; weights)
    @test recomputed ≈ readout(ws, "swiphase") rtol=1e-5
end
