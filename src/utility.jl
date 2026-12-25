struct NoCopy end

"""
    Data(mag, phase, header, TEs)

Defines a struct as input for `clearSWI`
"""
struct Data{M<:AbstractArray,P<:AbstractArray,H,T<:AbstractVector}
    mag::M
    phase::P
    header::H
    TEs::T
    # The type parameters let a compiled program resolve every call on the data.
    function Data(mag, phase, header, TEs)
        m, p, t = float.(mag), float.(phase), vec(TEs)
        return new{typeof(m),typeof(p),typeof(header),typeof(t)}(m, p, header, t)
    end
    # Without the copy, for a caller that hands over arrays it no longer uses
    function Data(::NoCopy, mag::AbstractArray{<:AbstractFloat}, phase::AbstractArray{<:AbstractFloat}, header, TEs)
        t = vec(TEs)
        return new{typeof(mag),typeof(phase),typeof(header),typeof(t)}(mag, phase, header, t)
    end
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
                writesteps=nothing,
                phase_unwrap_kernel=:dct,
                phase_mask=:voxelquality,
                mag_sens_source=:echo1,
                viewer_dir=nothing,
                phase_combine=:phase_snr,
                phase_mask_smooth_dims=:xyz,
                phase_mask_relaxation=:off)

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

* `phase_scaling_type` is the scaling function to create the phase mask and can be `:tanh` or `:negativetanh` for sigmoidal filtering, `:symmetrictanh` to darken both phase signs, or `:positive`, `:negative`, and `:triangular` for traditional SWI application.

* `phase_scaling_strength` adjusts the strength of the created phase mask. A higher `phase_scaling_strength` is a stronger phase appearance. With a traditional SWI `phase_scaling_type` it corresponds to the power or number of phase mask multiplications.

* Set `writesteps` to the path, where intermediate steps should be saved, e.g. `writesteps="/tmp/clearswi_steps"`. If set to `nothing`, intermediate steps won't be saved.

* Set `qsm` to true

* `phase_unwrap_kernel` is the kernel for `:laplacian` and `:laplacianslice` unwrapping, either `:dct` (mirror boundaries) or `:fft` (discrete Laplacian stencil with periodic boundaries)

* `phase_mask` selects the mask for the high-pass filter and the scaling of the phase mask. `:voxelquality` thresholds the smoothed ROMEO voxel quality map and weights the voxels by their quality for the `:tanh`, `:negativetanh` and `:symmetrictanh` scaling. `:robustmask` uses a mask from the first magnitude echo without additional weighting.

* `mag_sens_source` is the input for the sensitivity estimation, either `:echo1` for the first echo or `:rss` for the combined magnitude (root-sum-of-squares for `mag_combine=:SNR`)

* Set `viewer_dir` to the path, where the inputs for the CLEAR-SWI Viewer should be saved (`filtered_phase`, `voxelquality`, `estimator_mask`, `combined_mag` and `sensitivity_corrected_mag`, and `relaxation_weight` with `phase_mask_relaxation`). The command line also saves `aspireM`, the magnitude of all used echoes.

* `phase_combine` selects the weighting for the echo combination of the phase: `:phase_snr` (`mag * TE`), `:phase_var` (`mag^2 * TE^2`), `:average`, `:TEs`, `:mag` or `:simulated_mag`

* `phase_mask_smooth_dims` selects if the voxel quality map for `phase_mask=:voxelquality` is smoothed in 3D (`:xyz`) or slicewise (`:xy`)

* `phase_mask_relaxation` blends the phase mask toward its value at zero phase where the phase is unreliable (low voxel quality), which reduces dark artefacts near air-tissue interfaces. Areas with low magnitude stay dark. `:off` (default), `:balanced` relaxes only spatially extended dark areas and keeps small findings like veins and microbleeds, `:strong` relaxes all unreliable areas, `:extentgated` is `:balanced` but also relaxes extended areas of low magnitude, which can include larger focal low-signal lesions. Needs `phase_mask=:voxelquality` and a tanh `phase_scaling_type`; the smoothing follows `phase_mask_smooth_dims`.
"""
struct Options{C,S<:Union{AbstractArray,Nothing,Pair},P,H<:AbstractArray,R<:Real,Q<:Union{AbstractArray,Nothing}}
    mag_combine::C
    mag_sens::S
    mag_softplus::P
    phase_unwrap::Symbol
    phase_hp_sigma::H
    phase_scaling_type::Symbol
    phase_scaling_strength::R
    writesteps::Union{String,Nothing}
    qsm::Union{Bool,Symbol}
    qsm_mask::Q
    gpu::Union{Module,Nothing}
    phase_unwrap_kernel::Symbol
    phase_mask::Symbol
    mag_sens_source::Symbol
    viewer_dir::Union{String,Nothing}
    phase_combine::Symbol
    phase_mask_smooth_dims::Symbol
    phase_mask_relaxation::Symbol
end
function Options(; mag_combine=:SNR, mag_sens=nothing, mag_softplus=true, phase_unwrap=:laplacian, phase_hp_sigma=[4,4,0], phase_scaling_type=:tanh, phase_scaling_strength=4, writesteps=nothing, qsm=false, qsm_mask=nothing, gpu=nothing, phase_unwrap_kernel=:dct, phase_mask=:voxelquality, mag_sens_source=:echo1, viewer_dir=nothing, phase_combine=:phase_snr, phase_mask_smooth_dims=:xyz, phase_mask_relaxation=:off)
    writesteps = writesteps === nothing ? nothing : String(writesteps)
    viewer_dir = viewer_dir === nothing ? nothing : String(viewer_dir)
    Options(mag_combine, mag_sens, mag_softplus, phase_unwrap, phase_hp_sigma, phase_scaling_type, phase_scaling_strength, writesteps, qsm, qsm_mask, gpu, phase_unwrap_kernel, phase_mask, mag_sens_source, viewer_dir, phase_combine, phase_mask_smooth_dims, phase_mask_relaxation)
end

# saves floating point images as Float32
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
    settings = Pair{String,String}[]
    for fname in fieldnames(typeof(options))
        val = getfield(options, fname)
        if !(val isa AbstractArray && !(val isa Vector))
            push!(settings, string(fname) => string(val))
        end
    end
    write_settings_swi(path, settings)
    estimated = isnothing(options.mag_sens) || options.mag_sens isa Pair
    write_citations_swi(path, estimated, options.qsm, options.phase_unwrap)
end

function write_settings_swi(path, settings::Vector{Pair{String,String}})
    open(joinpath(path, "settings_swi.txt"), "w") do io
        println(io, "# CLEARSWI $(package_version(CLEARSWI))")
        println(io, "# julia: $VERSION")
        println(io, "# MriResearchTools: $(package_version(MriResearchTools))")
        println(io, "# ROMEO: $(package_version(MriResearchTools.ROMEO))")
        println(io)
        for (name, val) in settings
            println(io, name, ": ", val)
        end
        println(io, "CLEARSWI.jl github version-tag: $(package_version(CLEARSWI))")
    end
end

# The steps folder is often the only thing that travels with a result, so the
# references for what produced it belong next to the settings that produced it.
function write_citations_swi(path, sensitivity_estimated::Bool, qsm, phase_unwrap::Symbol)
    cite = [:clearswi]
    if sensitivity_estimated
        push!(cite, :homogeneity) # rather than supplied
    end
    if qsm === true
        append!(cite, [:tgv, :tgv_original, :romeo, :mcpc3ds])
    elseif phase_unwrap === :romeo
        push!(cite, :romeo)
    elseif startswith(String(phase_unwrap), "laplacian")
        push!(cite, :laplacian)
    end

    # One writer for the whole family, so the steps folder gets the same warning
    # about an unregistered citation that the CLIs get, instead of skipping it
    # silently, and the notices header is printed once rather than per notice.
    write_citations(path, "swi"; cite)
end
