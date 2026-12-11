@test Options().phase_mask_relaxation == :off

data_path = CLEARSWI.dir("test", "data", "small")
TEs = [4, 8, 12]
mag_nii = readmag("$data_path/Mag.nii")
hdr = mag_nii.header
phase_nii = readphase("$data_path/Phase.nii")
data = Data(mag_nii, phase_nii, hdr, TEs)

# invalid combinations stop instead of falling back
@test_throws ErrorException CLEARSWI.getswiphase(data, Options(phase_mask_relaxation=:unknown))
@test_throws ErrorException calculateSWI(data, Options(phase_mask_relaxation=:unknown))
@test_throws ErrorException CLEARSWI.getswiphase(data, Options(phase_mask_relaxation=:balanced, phase_mask=:robustmask))
@test_throws ErrorException CLEARSWI.getswiphase(data, Options(phase_mask_relaxation=:balanced, phase_scaling_type=:positive))

# the neutral level is the phase mask at zero phase
for type in (:tanh, :negativetanh, :symmetrictanh)
    @test CLEARSWI.createphasemask!([0.0, 1.0, -1.0], trues(3), type, 4)[1] ≈ CLEARSWI.relaxation_neutral_level(type)
end

# synthetic data with 1 mm voxels
function with_pixdim(header, xyz)
    h = deepcopy(header)
    h.pixdim = (h.pixdim[1], Float32.(xyz)..., h.pixdim[5:end]...)
    return h
end
hdr1 = with_pixdim(hdr, (1.0, 1.0, 1.0))
sz = (60, 60, 5)
synthetic(mag) = Data(mag, zeros(size(mag)), hdr1, [1])
function relax(swiphase, mag, weights, mode; dims=:xy, type=:tanh)
    r = copy(swiphase)
    CLEARSWI.relax_phasemask!(r, synthetic(mag), weights, Options(phase_mask_relaxation=mode, phase_mask_smooth_dims=dims, phase_scaling_type=type))
    return r
end
f0 = CLEARSWI.relaxation_neutral_level(:tanh)
low_vq = fill(0.2, sz)
dark = fill(0.1, sz)

# off leaves the mask unchanged
s = copy(dark)
@test isnothing(CLEARSWI.relax_phasemask!(s, synthetic(ones(sz)), low_vq, Options()))
@test s == dark

# unreliable phase with good magnitude is relaxed to the neutral level
r = copy(dark)
w = CLEARSWI.relax_phasemask!(r, synthetic(ones(sz)), low_vq, Options(phase_mask_relaxation=:strong, phase_mask_smooth_dims=:xy))
@test all(w .≈ 0)
@test all(r .≈ f0)
@test all(relax(dark, ones(sz), low_vq, :strong; type=:symmetrictanh) .≈ tanh(1))

# reliable phase is kept
@test relax(dark, ones(sz), ones(sz), :strong) ≈ dark

# outside the voxel quality mask nothing changes
vq_half = copy(low_vq)
vq_half[:, 31:end, :] .= 0
r = relax(dark, ones(sz), vq_half, :strong)
@test r[:, 40:end, :] ≈ dark[:, 40:end, :]
@test all(r[:, 1:20, :] .≈ f0)

# low magnitude stays dark
mag_spot = ones(sz)
mag_spot[28:32, 28:32, :] .= 0
r = relax(dark, mag_spot, low_vq, :strong)
@test r[30, 30, 3] < 0.3
@test r[10, 10, 3] ≈ f0

# balanced keeps an isolated dark voxel (a vein) and relaxes extended darkness
vein = fill(f0, sz)
vein[30, 30, :] .= 0.1
@test relax(vein, ones(sz), low_vq, :balanced)[30, 30, 3] ≈ 0.1
@test relax(vein, ones(sz), low_vq, :strong)[30, 30, 3] ≈ f0
@test relax(dark, ones(sz), low_vq, :balanced)[30, 30, 3] ≈ f0

# extentgated also relaxes an extended area of low magnitude, balanced keeps it dark
mag_area = ones(sz)
mag_area[26:34, 26:34, :] .= 0.1
@test relax(dark, mag_area, low_vq, :balanced)[30, 30, 3] < 0.2
@test relax(dark, mag_area, low_vq, :extentgated)[30, 30, 3] > 0.8

# :xy does not smooth across slices, :xyz does
sz7 = (60, 60, 7)
vq_slices = fill(0.2, sz7)
vq_slices[:, :, 4] .= 1
r_xy = relax(fill(0.1, sz7), ones(sz7), vq_slices, :strong; dims=:xy)
@test r_xy[:, :, 4] ≈ fill(0.1, 60, 60)
@test r_xy[30, 30, 3] ≈ f0
r_xyz = relax(fill(0.1, sz7), ones(sz7), vq_slices, :strong; dims=:xyz)
@test r_xyz[30, 30, 4] > 0.5

# real data: :strong relaxes at least as much as :balanced and :extentgated
swiphase(mode) = CLEARSWI.getswiphase(data, Options(phase_mask_relaxation=mode))
stock, balanced, strong, extentgated = swiphase.((:off, :balanced, :strong, :extentgated))
@test stock == CLEARSWI.getswiphase(data, Options())
dist(x) = abs.(x .- f0)
@test all(0 .<= balanced .<= 1)
@test any(dist(balanced) .< dist(stock) .- 1e-3)
@test any(dist(strong) .< dist(balanced) .- 1e-3)
@test all(dist(balanced) .<= dist(stock) .+ 1e-6)
@test all(dist(extentgated) .<= dist(balanced) .+ 1e-6)
@test all(dist(strong) .<= dist(balanced) .+ 1e-6)

# the relaxation weight goes to viewer_dir
viewer_dir = mktempdir()
CLEARSWI.getswiphase(data, Options(phase_mask_relaxation=:balanced, viewer_dir=viewer_dir))
@test isfile(joinpath(viewer_dir, "relaxation_weight.nii"))
viewer_off = mktempdir()
CLEARSWI.getswiphase(data, Options(viewer_dir=viewer_off))
@test !isfile(joinpath(viewer_off, "relaxation_weight.nii"))
