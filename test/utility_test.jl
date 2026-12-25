σ = [2,2,1]
phase_unwrap = :laplacian
phase_scaling_type = :linear
phase_scaling_strength = 4
tmp_folder = "tmp"
mag_combine = (:CNR=>(:gm, :wm))
o = Options(mag_combine=mag_combine, phase_hp_sigma=σ, phase_unwrap=phase_unwrap, phase_scaling_type=phase_scaling_type, phase_scaling_strength=phase_scaling_strength, writesteps=tmp_folder)
@test o.phase_hp_sigma == σ
@test o.phase_unwrap == phase_unwrap
@test o.phase_scaling_type == phase_scaling_type
@test o.phase_scaling_strength == phase_scaling_strength
@test o.mag_combine == (:CNR=>(:gm, :wm))
@test o.mag_sens === nothing
@test o.writesteps == "tmp"
@test o.mag_softplus == true

mkpath(tmp_folder)
saveconfiguration(o)
text = """mag_combine: :CNR => (:gm, :wm)
mag_sens: nothing
mag_softplus: true
phase_unwrap: laplacian
phase_hp_sigma: [2, 2, 1]
phase_scaling_type: linear
phase_scaling_strength: 4
writesteps: tmp
qsm: false
qsm_mask: nothing
gpu: nothing
phase_unwrap_kernel: dct
phase_mask: voxelquality
mag_sens_source: echo1
viewer_dir: nothing
phase_combine: phase_snr
phase_mask_smooth_dims: xyz
phase_mask_relaxation: off
CLEARSWI.jl github version-tag: $(pkgversion(CLEARSWI))
"""
file = "$tmp_folder/settings_swi.txt"
written = read(file, String)
# The record now opens with a version header, so that a steps folder on its own
# says which code produced it.
@test endswith(written, text)
@test occursin("# CLEARSWI $(pkgversion(CLEARSWI))", written)
@test occursin("# julia: $VERSION", written)
@test occursin("# MriResearchTools: $(pkgversion(CLEARSWI.MriResearchTools))", written)
rm(file)

# The references for what produced the folder belong next to the settings that
# produced it, and must cover only the methods this configuration uses.
citefile = "$tmp_folder/citations_swi.txt"
citations = read(citefile, String)
@test occursin("CLEAR-SWI", citations)
@test occursin("Fast phase unwrapping algorithm", citations)  # phase_unwrap = laplacian
@test !occursin("Rapid Opensource Minimum Spanning", citations) # ROMEO was not used
@test !occursin("Langkammer", citations)                        # qsm = false
rm(citefile)
try rm(tmp_folder) catch end

@test isdir(CLEARSWI.dir("test", "data", "small"))
