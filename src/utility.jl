"""
    Data(mag, phase, header, TEs)

Defines a struct as input for `clearSWI`
"""
struct Data
    mag::AbstractArray
    phase::AbstractArray
    header
    TEs::AbstractVector
    Data(mag, phase, header, TEs) = new(float.(mag), float.(phase), header, vec(TEs))
end
function Data(mag, phase, header)
    if size(mag,4) != 1
        error("Multi-echo data needs the echo times (TEs)")
    end
    Data(mag, phase, header, [1])
end

"""
    Options(;   mag_combine=:SNR,
                mag_sens=nothing,
                mag_softplus=true,
                phase_unwrap=:laplacian,
                phase_hp_sigma=[4,4,0],
                phase_scaling_type=:tanh,
                phase_scaling_strength=4,
                writesteps=nothing)

* `mag_combine` selects the echo combination for the magnitude. Options are 
    * `:SNR`
    * `:average`
    * `:last` to select the last echo
    * `(:CNR => (:gm, :wm))` to optimize the contrast between two selected tissues with the possible tissues classes to select in `src/tissue.jl`, currently only working for 7T
    * `(:echo => 3)` to select the 3rd echo 
    * `(:closest => 15.3)` to select the echo that is closest to 15.3 ms 
    * `(:SE => 15.3)` to simulate the contrast that would be achieved using a corresponding single-echo scan with 15.3 ms echo time.

* If `mag_sens` is set to an array, it is used instead of CLEAR-SWI sensitivity estimation. This can also be set to `mag_sens=[1]` to use the constant sensitivity of 1 and effectively avoid sensitivity correction. To change the sigma_mm value of the expected bias field size, set it to i.e. `mag_sens=(:sigma_mm => 7)`. The default is 7mm.

* To deactivate scaling of the combined magnitude with the softplus function, use `mag_softplus=false`.

* `phase_unwrap` is either `:laplacian`, `:romeo`, or `:laplacianslice` (slicewise laplacian unwrapping)

* The `phase_hp_sigma` is used for high-pass filtering and is given in voxel for the [x,y,z]-dimension.  

* `phase_scaling_type` is the scaling function to create the phase mask and can be `:tanh` or `:negativetanh` for sigmoidal filtering, `:symmetrictanh` to darken both phase signs (the darkening of `:tanh` and `:negativetanh` added), or `:positive`, `:negative`, and `:triangular` for traditional SWI application.

* `phase_scaling_strength` adjusts the strength of the created phase mask. A higher `phase_scaling_strength` is a stronger phase appearance. With a traditional SWI `phase_scaling_type` it corresponds to the power or number of phase mask multiplications.

* Set `writesteps` to the path, where intermediate steps should be saved, e.g. `writesteps="/tmp/clearswi_steps"`. If set to `nothing`, intermediate steps won't be saved.

* Set `qsm` to true

* `phase_unwrap_kernel` selects which Laplacian discretisation is used for `phase_unwrap=:laplacian` or `:laplacianslice`. `:dct` (default) uses MriResearchTools' Schofield-Zhu DCT formulation (mirror boundaries, continuous Laplacian); `:fft` uses a discrete 5-/7-point Laplacian stencil applied in k-space (periodic boundaries), following the Bilgic reference. On in-vivo data the two differ noticeably near brain boundaries. With `phase_unwrap=:laplacianslice` each slice is unwrapped in-plane with no through-slice coupling, whereas the 3D `:laplacian` path couples z isotropically (`z_weight=1`).

* `phase_mask` selects how the mask for the phase processing is generated. The binary mask seeds the high-pass filtering, and the weights drive the weighted median of the absolute phase inside the mask that sets the `:tanh`, `:negativetanh` and `:symmetrictanh` scaling. `:robustmask` uses the magnitude-based `robustmask(mag[echo1])` as the mask and as binary weights. `:voxelquality` (default) smooths the ROMEO voxel quality map (`weights=:romeo6`) with a 2 mm gaussian and thresholds it at 0.4 for the binary mask; the unsmoothed quality map, clamped to [0,1], serves as the weights. Low-quality voxels (veins, brain edge, out-of-brain, pathology) are thereby down-weighted and do not inflate the scale estimate. In both cases the phase outside the mask is not set to zero.

* `mag_sens_source` selects the input for the sensitivity estimation. `:echo1` (default) estimates the bias field from the first magnitude echo; `:rss` estimates it from the combined magnitude (root-sum-of-squares for the default `mag_combine=:SNR`).

* `viewer_dir` is the folder into which the CLEAR-SWI Viewer recompute inputs are written (in addition to the regular outputs). When set, six extra files are saved there: `aspireM` (the 4D per-echo input magnitude), `filtered_phase` (the unwrapped + echo-combined + high-pass-filtered field that feeds the phase mask), `voxelquality` and `estimator_mask` (the weights and the binary mask of the tanh scale estimate, see `phase_mask`; under `:robustmask` both are the binary mask), and the `combined_mag` / `sensitivity_corrected_mag` pair (their ratio lets the viewer recover the sensitivity field). These bare stems are the names the viewer's classifier expects. If set to `nothing`, they are not written.

* `phase_combine` selects the per-echo weighting used when the echoes are combined into the B0-like field (`MriResearchTools.calculateB0_unwrapped`). `:phase_snr` (default) weights by `mag * TE`. `:phase_var` weights by `mag^2 * TE^2`, which is the inverse-variance (minimum-variance / MLE) weighting for a field estimate under Gaussian phase noise with `sigma_phase = 1/SNR`. `:average`, `:TEs`, `:mag` and `:simulated_mag` are also accepted, see `get_B0_phase_weighting`.

* `phase_mask_smooth_dims` selects the dimensionality of the 2 mm gaussian that smooths the voxel quality map before it is thresholded into the binary mask (`phase_mask=:voxelquality` only; ignored for `:robustmask`). `:xyz` (default) smooths the volume in all three dimensions, as CLEAR-SWI always has. `:xy` smooths in-plane only, with no through-slice component, so each slice's mask is independent of its neighbours. On isotropic data the difference is small, but on a thick-slice protocol (e.g. 6.875 x 6.875 x 1.5 mm) 3D smoothing pulls in many more slices than 2D and the resulting masks genuinely differ. `:xyz` uses the through-slice information that is there.
"""
struct Options
    mag_combine
    mag_sens::Union{AbstractArray, Nothing, Pair}
    mag_softplus
    phase_unwrap::Symbol
    phase_hp_sigma::AbstractArray
    phase_scaling_type::Symbol
    phase_scaling_strength::Real
    writesteps::Union{AbstractString, Nothing}
    qsm::Union{Bool, Symbol}
    qsm_mask::Union{AbstractArray, Nothing}
    gpu::Union{Module, Nothing}
    phase_unwrap_kernel::Symbol
    phase_mask::Symbol
    mag_sens_source::Symbol
    viewer_dir::Union{AbstractString, Nothing}
    phase_combine::Symbol
    phase_mask_smooth_dims::Symbol
end
function Options(; mag_combine=:SNR, mag_sens=nothing, mag_softplus=true, phase_unwrap=:laplacian, phase_hp_sigma=[4,4,0], phase_scaling_type=:tanh, phase_scaling_strength=4, writesteps=nothing, qsm=false, qsm_mask=nothing, gpu=nothing, phase_unwrap_kernel=:dct, phase_mask=:voxelquality, mag_sens_source=:echo1, viewer_dir=nothing, phase_combine=:phase_snr, phase_mask_smooth_dims=:xyz)
    Options(mag_combine, mag_sens, mag_softplus, phase_unwrap, phase_hp_sigma, phase_scaling_type, phase_scaling_strength, writesteps, qsm, qsm_mask, gpu, phase_unwrap_kernel, phase_mask, mag_sens_source, viewer_dir, phase_combine, phase_mask_smooth_dims)
end

"""
    savenii_out(image, name, writedir, header=nothing)

Save an image result the way CLEAR-SWI stores its outputs: floating-point images
are written as `Float32`. The processing runs in `Float64` where it happens to
promote (softplus quantile, B0 combination), but the stored outputs are display
products that don't need it; `Float32` halves the file size. Masks and integer
maps pass through unchanged. Like
`savenii` this is a no-op when `writedir` is `nothing`, so the `Float32`
copy is only made when a file is actually written.
"""
savenii_out(image, name, writedir, header=nothing) =
    isnothing(writedir) ? nothing : savenii(_store_f32(image), name, writedir, header)
_store_f32(x::AbstractArray{Float32}) = x
_store_f32(x::AbstractArray{<:AbstractFloat}) = Float32.(x)
_store_f32(x) = x

"""
    saveconfiguration(options::Options, path=options.writesteps)

Saves the configuration in "settings_swi.txt" and the references for the methods
this configuration actually uses in "citations_swi.txt", both under `path`.
"""
function saveconfiguration(options::Options, path=options.writesteps)
    open(joinpath(path, "settings_swi.txt"), "w") do io
        println(io, "# CLEARSWI $(package_version(CLEARSWI))")
        println(io, "# julia: $VERSION")
        println(io, "# MriResearchTools: $(package_version(MriResearchTools))")
        println(io, "# ROMEO: $(package_version(MriResearchTools.ROMEO))")
        println(io)
        for fname in fieldnames(typeof(options))
            val = getfield(options, fname)
            if !(val isa AbstractArray && !(val isa Vector))
                println(io, "$fname: " * string(val))
            end
        end
        println(io, "CLEARSWI.jl github version-tag: $(package_version(CLEARSWI))")
    end
    write_citations_swi(options, path)
end

# The steps folder is often the only thing that travels with a result, so the
# references for what produced it belong next to the settings that produced it.
function write_citations_swi(options::Options, path)
    cite = [:clearswi]
    if isnothing(options.mag_sens) || options.mag_sens isa Pair
        push!(cite, :homogeneity) # sensitivity was estimated rather than supplied
    end
    if options.qsm === true
        append!(cite, [:tgv, :tgv_original, :romeo, :mcpc3ds])
    elseif options.phase_unwrap === :romeo
        push!(cite, :romeo)
    elseif startswith(String(options.phase_unwrap), "laplacian")
        push!(cite, :laplacian)
    end

    # One writer for the whole family, so the steps folder gets the same warning
    # about an unregistered citation that the CLIs get, instead of skipping it
    # silently, and the notices header is printed once rather than per notice.
    write_citations(path, "swi"; cite)
end
