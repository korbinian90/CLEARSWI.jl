# phase_mask_smooth_dims picks the dimensionality of the 2 mm gaussian that smooths the
# ROMEO voxelquality map before it is thresholded into the binary phase mask.
#
#   :xyz (default) - smooth the volume in 3D, what CLEAR-SWI has always done.
#   :xy            - in-plane only, no through-slice component.
#
# On a thick-slice protocol the two give genuinely different masks.

data_path = CLEARSWI.dir("test", "data", "small")
TEs = [4, 8, 12]
mag_nii = readmag("$data_path/Mag.nii")
hdr = mag_nii.header
phase_nii = readphase("$data_path/Phase.nii")
data = Data(mag_nii, phase_nii, hdr, TEs)

# Fresh header with a different voxel size; the fixture header must not be mutated.
function with_pixdim(header, xyz)
    h = deepcopy(header)
    h.pixdim = (h.pixdim[1], Float32.(xyz)..., h.pixdim[5:end]...)
    return h
end

# --- Options plumbing --------------------------------------------------------
@test Options().phase_mask_smooth_dims == :xyz
@test Options(phase_mask_smooth_dims=:xy).phase_mask_smooth_dims == :xy

# --- the default is bit-identical to the pre-option 3D behaviour -------------
vq = CLEARSWI.getvoxelquality(data)
vq[.!isfinite.(vq)] .= 0
sigma_vox = 2 ./ hdr.pixdim[2:4]
legacy = CLEARSWI.gaussiansmooth3d(vq, sigma_vox)   # literally what getphasemask did before
@test CLEARSWI.smooth_voxelquality(vq, sigma_vox, :xyz) == legacy

mask_default, w_default = CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality))
@test mask_default == (legacy .> 0.4)
@test mask_default == CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xyz))[1]
# the weights are the unsmoothed quality map, so the smoothing dims must not touch them
@test CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))[2] == w_default

# --- :xy applies no through-slice smoothing at all ---------------------------
# A single bright slice must stay inside its slice; in 3D it bleeds into the neighbours.
plane = zeros(Float32, 20, 20, 11)
plane[:, :, 6] .= 1
sm_xy = CLEARSWI.smooth_voxelquality(plane, [2.0, 2.0, 2.0], :xy)
@test all(sm_xy[:, :, [1:5; 7:11]] .== 0)   # nothing leaked out of slice 6
@test all(sm_xy[:, :, 6] .> 0)              # slice 6 itself was smoothed in-plane
sm_xyz = CLEARSWI.smooth_voxelquality(plane, [2.0, 2.0, 2.0], :xyz)
@test any(sm_xyz[:, :, 5] .> 0)             # 3D does bleed into the neighbouring slice

# Zeroing the sigma is equivalent to excluding the dimension, because getboxsizes(0, n)
# returns boxes of width 1 and gaussiansmooth3d! skips any box with width < 3.
@test all(CLEARSWI.MriResearchTools.getboxsizes(0, 3) .== 1)
@test CLEARSWI.gaussiansmooth3d(plane, [2.0, 2.0, 0]) == sm_xy

# --- anisotropic data: the two settings give different masks -----------------
# 6.875 x 6.875 x 1.5 mm, i.e. 2 mm is 0.29 in-plane voxels but 1.33 slices, so essentially
# all of the smoothing is through-slice and dropping it has to change the mask.
data_aniso = Data(mag_nii, phase_nii, with_pixdim(hdr, (6.875, 6.875, 1.5)), TEs)
mask_aniso_xyz, = CLEARSWI.getphasemask(data_aniso, Options(phase_mask=:voxelquality))
mask_aniso_xy, = CLEARSWI.getphasemask(data_aniso, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))
@test mask_aniso_xyz != mask_aniso_xy

# --- isotropic and coarse: the through-slice sigma rounds away, masks agree --
# 4 mm isotropic gives sigma = 0.5 voxels on every axis, which getboxsizes turns into
# width-1 boxes, so no axis is smoothed and there is nothing for :xy to drop.
data_iso = Data(mag_nii, phase_nii, with_pixdim(hdr, (4.0, 4.0, 4.0)), TEs)
mask_iso_xyz, = CLEARSWI.getphasemask(data_iso, Options(phase_mask=:voxelquality))
mask_iso_xy, = CLEARSWI.getphasemask(data_iso, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))
@test mask_iso_xyz == mask_iso_xy

# --- unknown values error ----------------------------------------------------
@test_throws ErrorException CLEARSWI.smooth_voxelquality(vq, sigma_vox, :inplane)
@test_throws ErrorException CLEARSWI.getphasemask(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:slicewise))

# --- the 2-D setting reconstructs end to end --------------------------------
swi_xy = calculateSWI(data, Options(phase_mask=:voxelquality, phase_mask_smooth_dims=:xy))
@test all(isfinite, swi_xy)
@test size(swi_xy) == size(mag_nii)[1:3]
