# load data
data_path = CLEARSWI.dir("test", "data", "small")
TEs = [4, 8, 12]

mag_nii = readmag("$data_path/Mag.nii")
hdr = mag_nii.header
phase_nii = readphase("$data_path/Phase.nii")

m = "Multi-echo data needs the echo times (TEs)"
@test_throws ErrorException(m) Data(mag_nii, phase_nii, hdr)

data = Data(mag_nii, phase_nii, hdr, TEs)

# echo formatting test for 2d row vector
Data(mag_nii, phase_nii, hdr, [4 8 12])

# default test
swi = calculateSWI(data, Options(phase_unwrap=:romeo))
mip = createMIP(swi)
mIP = createIntensityProjection(swi, minimum)
MIP = createIntensityProjection(swi, maximum)
meanIP = createIntensityProjection(swi, mean)

# the intensity projection header places slab k at the centre of input slices k..k+d-1
let h = copy(hdr), d = 7
    h.quatern_b, h.quatern_c, h.quatern_d = 0.1f0, -0.2f0, 0.3f0
    h.qform_code, h.sform_code = 1, 0
    for qfac in (1, -1)
        h.pixdim = (Float32(qfac), h.pixdim[2:end]...)
        A, Am = CLEARSWI.MriResearchTools.NIfTI.getaffine(h), CLEARSWI.MriResearchTools.NIfTI.getaffine(intensityprojection_header(h, d))
        @test Am * [2, 3, 4, 1] ≈ A * [2, 3, 4 + (d - 1) / 2, 1]
    end
    h.sform_code = 1
    h.srow_x, h.srow_y, h.srow_z = (0.5f0, 0.1f0, 0.2f0, -10f0), (0f0, 0.9f0, -0.3f0, 5f0), (0.1f0, 0f0, 1.5f0, 20f0)
    A, Am = CLEARSWI.MriResearchTools.NIfTI.getaffine(h), CLEARSWI.MriResearchTools.NIfTI.getaffine(intensityprojection_header(h, d))
    @test Am * [2, 3, 4, 1] ≈ A * [2, 3, 4 + (d - 1) / 2, 1]
    @test Am[1:3, 1:3] == A[1:3, 1:3]
end

# single-echo
se_data = Data(mag_nii[:,:,:,1], phase_nii[:,:,:,1], hdr)
for o in (Options(), Options(phase_unwrap=:romeo))
    se_swi = calculateSWI(se_data, o)
    @test size(se_swi) == size(mag_nii)[1:3]
    @test all(isfinite, se_swi)
    createMIP(se_swi)
end

options = [
    Options()
    Options(phase_hp_sigma=[6,6,3])
    Options(phase_scaling_type=:positive)
    Options(phase_scaling_type=:negativetanh)
    Options(phase_scaling_type=:symmetrictanh)
    Options(phase_scaling_type=:negative)
    Options(phase_scaling_type=:triangular)
    Options(phase_scaling_strength=6)
    Options(phase_scaling_strength=200)
    Options(mag_combine=:CNR=>(:wm, :gm))
    Options(mag_combine=:CNR=>(:wm, :ven))
    Options(mag_combine=:CNR=>(:wm, :csf))
    Options(mag_combine=:CNR=>(:ms, :iron_ring))
    Options(mag_combine=:average)
    Options(mag_combine=:SE=>10)
    Options(mag_combine=:SE=>5)
    Options(mag_combine=(:closest=>5)) # 1
    Options(mag_combine=(:echo=>2)) # 2
    Options(mag_combine=:last) # 3
    Options(mag_softplus=false)
    Options(mag_sens=[1])
    Options(mag_sens=(:sigma_mm => 3))
    Options(mag_sens_source=:rss)
]
@test Options(mag_sens_source=:rss).mag_sens_source == :rss
@test_throws ErrorException calculateSWI(data, Options(mag_sens_source=:sos))
# the simulated single echo weights each echo by the part of its interval it covers
@test CLEARSWI.get_single_echo_weighting([4, 8, 12, 16], 7) == [1, 1, 0.5, 0]
@test CLEARSWI.get_single_echo_weighting([4, 8, 12, 16], 10) == [1, 1, 1, 1]
@test CLEARSWI.get_single_echo_weighting([4, 12, 16], 12) == [0.25, 1, 1] # uneven spacing
@test CLEARSWI.get_single_echo_weighting([5, 5, 5], 5) == [1, 1, 1]
@test_throws ErrorException CLEARSWI.get_single_echo_weighting([8, 4, 12], 8)
# TODO
wrong_options = [
    Options(;phase_scaling_strength=-5)
    Options(;phase_scaling_strength=0)
    Options(;mag_combine=:SE=>0)
    Options(;mag_combine=:SE=>500)
]

s = []
for o in options
    # change phase unwrap to romeo
    kw = Dict(f=>getfield(o,f) for f in fieldnames(typeof(o)))
    o = Options(; kw..., phase_unwrap=:romeo)
    push!(s, calculateSWI(data, o)[:,:,20])
end

# all results should be different
for i in eachindex(s), j in 1:(i-1)
    @test s[i] != s[j]
    if s[i] == s[j]
        @show (i,j)
    end
end

# a mag_sens pair other than :sigma_mm => value is an error, not a division by the pair
@test_throws ArgumentError calculateSWI(data, Options(mag_sens=:sigma=>7))

# Without a QSM backend, which a statically compiled program leaves out, calculateSWI
# infers as concrete arrays. A loaded backend adds the QSM path, whose type is not
# inferable, so the check depends on no other test item having loaded one.
qsm_backend = any(ext -> Base.get_extension(CLEARSWI.MriResearchTools, ext) !== nothing,
                  (:QSMExt, :QuantitativeSusceptibilityMappingTGVExt))
for o in (Options(), Options(mag_sens=:sigma_mm=>7), Options(phase_scaling_type=:positive, phase_scaling_strength=2))
    T = only(Base.return_types(calculateSWI, (typeof(data), typeof(o))))
    @test all(isconcretetype, Base.uniontypes(T)) skip=qsm_backend
end

# average of the selected echoes
mag_avg = reshape(Float64.(1:2*2*1*5), 2, 2, 1, 5)
@test CLEARSWI.combine_echoes_swi(mag_avg, 1:5, :average => 2:3) == (mag_avg[:,:,:,2] .+ mag_avg[:,:,:,3]) ./ 2
@test CLEARSWI.combine_echoes_swi(mag_avg, 1:5, :average => 2) == mag_avg[:,:,:,2]

# voxels outside the mask do not change the scaling and stay in [0, 1]
x_in = collect(range(-3.0, 3.0; length=61))
in_mask = [trues(61); falses(20)]
for type in (:positive, :negative, :triangular), strength in (4, 4.5)
    quiet = CLEARSWI.createphasemask!([x_in; zeros(20)], in_mask, type, strength)
    noisy = CLEARSWI.createphasemask!([x_in; fill(50.0, 10); fill(-50.0, 10)], in_mask, type, strength)
    @test quiet[1:61] == noisy[1:61]
    @test all(0 .<= noisy .<= 1)
end
# a phase sign without in-mask voxels
@test all(0 .<= CLEARSWI.createphasemask!([1.0, 2.0, 3.0, 4.0, -1.0, -2.0], [trues(4); falses(2)], :triangular, 4) .<= 1)

# magnitude scaling with the background removed, softplus needs a scale above zero
let mag = zeros(Float32, 20, 20, 10)
    @test CLEARSWI.softplus_scaling(mag, true) == mag
    @test CLEARSWI.softplus_scaling([zeros(9); Inf], true) == [zeros(9); Inf]
    mag[5:12, 5:12, 3:8] .= rand(Float32, 8, 8, 6) .+ 1 # less than 10% of the image
    for para in (true, 0.5, (0.5, 2))
        scaled = CLEARSWI.softplus_scaling(mag, para)
        @test all(isfinite, scaled)
        @test iszero(scaled[mag .== 0])
        @test all(>(0), scaled[mag .> 0])
    end
end
