data_path = CLEARSWI.dir("test", "data", "small")
TEs = [4, 8, 12]
mag_nii = readmag("$data_path/Mag.nii")
hdr = mag_nii.header
phase_nii = readphase("$data_path/Phase.nii")
data = Data(mag_nii, phase_nii, hdr, TEs)

function with_pixdim(header, xyz)
    h = deepcopy(header)
    h.pixdim = (h.pixdim[1], Float32.(xyz)..., h.pixdim[5:end]...)
    return h
end

@test Options().phase_mask_smooth_dims == :xyz
@test Options(phase_mask_smooth_dims=:xy).phase_mask_smooth_dims == :xy

# :xyz smooths in 3D
vq = CLEARSWI.getvoxelquality(data)
vq[.!isfinite.(vq)] .= 0
sigma_vox = 2 ./ hdr.pixdim[2:4]
smooth = CLEARSWI.gaussiansmooth3d(vq, sigma_vox)
@test CLEARSWI.smooth_voxelquality(vq, sigma_vox, :xyz) == smooth

mask_default, w_default = CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality))
@test mask_default == (smooth .> 0.4)
@test mask_default == CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xyz))[1]
# the weights are not smoothed
@test CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))[2] == w_default

# :xy does not smooth across slices
plane = zeros(Float32, 20, 20, 11)
plane[:, :, 6] .= 1
sm_xy = CLEARSWI.smooth_voxelquality(plane, [2.0, 2.0, 2.0], :xy)
@test all(sm_xy[:, :, [1:5; 7:11]] .== 0)
@test all(sm_xy[:, :, 6] .> 0)
sm_xyz = CLEARSWI.smooth_voxelquality(plane, [2.0, 2.0, 2.0], :xyz)
@test any(sm_xyz[:, :, 5] .> 0)

# a sigma of zero does not smooth
@test all(CLEARSWI.MriResearchTools.getboxsizes(0, 3) .== 1)
@test CLEARSWI.gaussiansmooth3d(plane, [2.0, 2.0, 0]) == sm_xy

# mostly smoothed across slices, so the masks differ
data_aniso = Data(mag_nii, phase_nii, with_pixdim(hdr, (6.875, 6.875, 1.5)), TEs)
mask_aniso_xyz, = CLEARSWI.getphasemask(data_aniso, Options(phase_mask=:voxelquality))
mask_aniso_xy, = CLEARSWI.getphasemask(data_aniso, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))
@test mask_aniso_xyz != mask_aniso_xy

# voxels too large for any smoothing
data_iso = Data(mag_nii, phase_nii, with_pixdim(hdr, (4.0, 4.0, 4.0)), TEs)
mask_iso_xyz, = CLEARSWI.getphasemask(data_iso, Options(phase_mask=:voxelquality))
mask_iso_xy, = CLEARSWI.getphasemask(data_iso, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))
@test mask_iso_xyz == mask_iso_xy

# unknown values
@test_throws ErrorException CLEARSWI.smooth_voxelquality(vq, sigma_vox, :inplane)
@test_throws ErrorException CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:slicewise))

swi_xy = calculateSWI(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))
@test all(isfinite, swi_xy)
@test size(swi_xy) == size(mag_nii)[1:3]
