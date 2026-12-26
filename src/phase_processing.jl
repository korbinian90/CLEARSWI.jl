# The phase options, one by one for the same reason as in getswimag
getswiphase(data, options) = getswiphase(data, PhaseOptions(options))

struct PhaseOptions{H,R,Q}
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
    viewer_dir::Union{String,Nothing}
    phase_combine::Symbol
    phase_mask_smooth_dims::Symbol
    phase_mask_relaxation::Symbol
end
PhaseOptions(o::Options) = PhaseOptions(o.phase_unwrap, o.phase_hp_sigma, o.phase_scaling_type, o.phase_scaling_strength, o.writesteps, o.qsm, o.qsm_mask, o.gpu, o.phase_unwrap_kernel, o.phase_mask, o.viewer_dir, o.phase_combine, o.phase_mask_smooth_dims, o.phase_mask_relaxation)

function getswiphase(data, options::PhaseOptions)
    check_phase_mask_relaxation(options)
    mask, weights = getphasemask(data, options)
    savenii(mask, "maskforphase", options.writesteps, data.header)
    return getswiphase(getcombinedphase(data, options, mask), mask, weights, data, options)
end

# A function barrier: the type of the combined phase depends on the options
function getswiphase(combined, mask, weights, data, options)
    # the masked high pass is 0/0 in lines without mask voxels
    combined[.!isfinite.(combined)] .= 0
    # before createphasemask!, which overwrites combined
    savenii_out(combined, "filtered_phase", options.viewer_dir, data.header)
    savenii_out(weights, "voxelquality", options.viewer_dir, data.header)
    savenii_out(Float32.(mask), "estimator_mask", options.viewer_dir, data.header)
    swiphase = createphasemask!(combined, mask, options.phase_scaling_type, options.phase_scaling_strength; weights=weights)
    w = relax_phasemask!(swiphase, data, weights, options)
    isnothing(w) || savenii_out(w, "relaxation_weight", options.viewer_dir, data.header)
    savenii(swiphase, "swiphase", options.writesteps, data.header)
    return swiphase
end

# returns the binary mask for the high-pass filter and the weights for the tanh scale
function getphasemask(data, options; threshold=0.4)
    if options.phase_mask == :voxelquality
        vq = getvoxelquality(data)
        vq[.!isfinite.(vq)] .= 0
        savenii(vq, "vq", options.writesteps, data.header)
        sigma_vox = 2 ./ spatial_pixdim(data) # 2 mm in voxels
        smooth = smooth_by_dims(vq, sigma_vox, options.phase_mask_smooth_dims)
        savenii(smooth, "smooth", options.writesteps, data.header)
        mask = smooth .> threshold
        savenii(mask, "vq_mask", options.writesteps, data.header)
        weights = clamp.(vq, 0, 1)
    elseif options.phase_mask == :robustmask
        mask = robustmask(view(data.mag,:,:,:,1))
        weights = Float32.(mask) # the type of the voxel quality
    else
        error("phase_mask must be :voxelquality or :robustmask, got $(options.phase_mask)")
    end
    return mask, weights
end

# :romeo6 also uses the magnitude, which removes ghosts better
function getvoxelquality(data)
    if ndims(data.phase) == 3 || size(data.phase, 4) == 1
        return romeovoxelquality(view(data.phase, :, :, :, 1); mag=view(data.mag, :, :, :, 1), weights=:romeo6)
    end
    return romeovoxelquality(data.phase; TEs=data.TEs, mag=data.mag, weights=:romeo6)
end

function smooth_by_dims(image, sigma_vox, smooth_dims; mask=nothing)
    if smooth_dims == :xyz
        return gaussiansmooth3d(image, sigma_vox; mask)
    elseif smooth_dims == :xy
        return gaussiansmooth3d(image, [sigma_vox[1], sigma_vox[2], 0]; mask, dims=1:2)
    end
    error("phase_mask_smooth_dims must be :xyz or :xy, got $smooth_dims")
end

# empirical ratio of the weighted median of the absolute phase to the median of the
# positive phase, keeps the meaning of phase_scaling_strength
const WEIGHTED_MEDIAN_CALIB = 0.785

# lower weighted median, the unweighted median if all weights are zero
function weighted_median(x::AbstractVector, w::AbstractVector)
    p = sortperm(x)
    xs = x[p]; ws = w[p]
    # a Float32 sum stops growing at 2^24
    total = sum(Float64, ws)
    total <= 0 && return MriResearchTools._median!(copy(x))
    half = total / 2
    acc = 0.0
    @inbounds for i in eachindex(xs)
        acc += ws[i]
        acc >= half && return xs[i]
    end
    return xs[end]
end

# weighted median of the absolute phase inside the mask
function tanh_scale(swiphase, mask, weights)
    sel = mask .& isfinite.(swiphase) .& isfinite.(weights) .& (weights .> 0)
    scale = weighted_median(abs.(swiphase[sel]), weights[sel]) / WEIGHTED_MEDIAN_CALIB
    scale > 0 || error("The phase mask cannot be scaled: the weighted median of the absolute filtered phase is $scale. Check for large areas of constant phase inside the mask")
    return scale
end

# quantiles from inside the mask (if not empty), clamped to [0, 1] for voxels outside
function rescale_in_mask(phase, mask, a, b)
    isempty(phase) && return Float64.(phase)
    any(mask) || (mask = trues(size(phase)))
    return clamp.(robustrescale(phase, a, b; mask), 0, 1)
end

function createphasemask!(swiphase, mask, phase_scaling_type, phase_scaling_strength; weights=Float64.(mask))
    pos = swiphase .> 0

    if phase_scaling_type == :negativetanh
        swiphase = -swiphase
        phase_scaling_type = :tanh
    end

    if phase_scaling_type in (:tanh, :symmetrictanh)
        symmetric = phase_scaling_type == :symmetrictanh
        # assigned only once, otherwise the closure boxes m
        m = tanh_scale(swiphase, mask, weights) * (10 / phase_scaling_strength)
        f(x) = (1 + tanh(1 - x/m)) / 2
        if symmetric
            swiphase .= f.(swiphase) .+ f.(.-swiphase) .- 1
        else
            swiphase .= f.(swiphase)
        end

    elseif phase_scaling_type == :positive
        swiphase[.!pos] .= 1
        swiphase[pos] .= rescale_in_mask(swiphase[pos], mask[pos], 1, 0) .^ phase_scaling_strength

    elseif phase_scaling_type == :negative
        swiphase[pos] .= 1
        swiphase[.!pos] .= rescale_in_mask(swiphase[.!pos], mask[.!pos], 0, 1) .^ phase_scaling_strength

    elseif phase_scaling_type == :triangular
        swiphase[pos] .= rescale_in_mask(swiphase[pos], mask[pos], 1, 0) .^ phase_scaling_strength
        swiphase[.!pos] .= rescale_in_mask(swiphase[.!pos], mask[.!pos], 0, 1) .^ phase_scaling_strength

    else
        error("$phase_scaling_type not defined for SWI")
    end
    swiphase[swiphase .< 0] .= 0
    return swiphase
end

function getcombinedphase(data, options, mask)
    save(image, name) = savenii(image, name, options.writesteps, data.header)

    if options.qsm == :input
        @assert size(data.phase, 4) == 1 "QSM input must be a single echo"
        return high_pass_qsm(data.phase, options, mask, save)

    elseif options.qsm
        return qsm_contrast(data, options, save)

    elseif options.phase_unwrap == :laplacian
        return laplacian_combine(data, options, mask, save)

    elseif options.phase_unwrap == :laplacianslice
        return laplacianslice_combine(data, options, mask, save)

    elseif options.phase_unwrap == :romeo
        return romeo_combine(data, options, mask, save)
    end

    error("Unwrapping $(options.phase_unwrap) not defined!")
end

function qsm_contrast(data, options, save)
    vsz = (data.header.pixdim[2], data.header.pixdim[3], data.header.pixdim[4])
    TEs = to_dim(data.TEs, Val(4))
    mask = options.qsm_mask
    
    if isnothing(mask)
        mask = qsm_mask_filled(data.phase[:,:,:,1])
    end

    # the keyword arguments with static types: gpu is a module or nothing
    gpu = options.gpu
    combined = if gpu === nothing
        qsm_romeo_B0(data.phase, data.mag, mask, TEs, vsz, B0=3; gpu=nothing, save, iterations=800, erosions=0)
    else
        qsm_romeo_B0(data.phase, data.mag, mask, TEs, vsz, B0=3; gpu, save, iterations=800, erosions=0)
    end
    save(combined, "qsm_romeo_B0")
    combined = high_pass_qsm(combined, options, mask, save)
    return combined
end

function high_pass_qsm(qsm, options, mask, save)
    qsm .-= gaussiansmooth3d(qsm, options.phase_hp_sigma; mask, dims=1:2)
    save(qsm, "filteredphase")
    return qsm
end

function getlaplacianunwrap(kernel)
    if kernel == :dct
        return laplacianunwrap
    elseif kernel == :fft
        return laplacianunwrap_fft # TODO z_weight for anisotropic voxels (3D only)
    end
    error("phase_unwrap_kernel must be :dct or :fft, got $kernel")
end

function laplacian_combine(data, options, mask, save)
    TEs = to_dim(data.TEs, Val(4))
    unwrap = getlaplacianunwrap(options.phase_unwrap_kernel)
    unwrapped = similar(data.phase)
    for iEco in axes(data.phase, 4)
        unwrapped[:,:,:,iEco] .= unwrap(view(data.phase,:,:,:,iEco))
    end
    save(unwrapped, "unwrappedphase")

    for iEco in axes(data.phase, 4)
        smoothed = gaussiansmooth3d(unwrapped[:,:,:,iEco], options.phase_hp_sigma; mask, dims=1:3)
        unwrapped[:,:,:,iEco] .-= smoothed
    end
    combined = combine_phase(unwrapped, data.mag, TEs; type=options.phase_combine)
    save(unwrapped, "filteredphase")
    save(combined, "combinedphase")
    return combined
end

function laplacianslice_combine(data, options, mask, save)
    TEs = to_dim(data.TEs, Val(4))
    unwrap = getlaplacianunwrap(options.phase_unwrap_kernel)
    unwrapped = similar(data.phase)
    for iEco in axes(data.phase, 4), iSlc in axes(data.phase, 3)
        unwrapped[:,:,iSlc,iEco] .= unwrap(view(data.phase,:,:,iSlc,iEco))
        smoothed = gaussiansmooth3d(unwrapped[:,:,iSlc,iEco], options.phase_hp_sigma; mask=mask[:,:,iSlc], dims=1:2)
        unwrapped[:,:,iSlc,iEco] .-= smoothed
    end
    combined = combine_phase(unwrapped, data.mag, TEs; type=options.phase_combine)
    save(unwrapped, "unwrappedphase")
    save(combined, "combinedphase")
    return combined
end

function romeo_combine(data, options, mask, save)
    TEs = to_dim(data.TEs, Val(4))
    unwrapped = romeo(data.phase; data.mag, TEs)#, mask = mask)
    save(unwrapped, "unwrappedphase")

    combined = combine_phase(unwrapped, data.mag, TEs; type=options.phase_combine)
    save(combined, "combinedphase")

    combined .-= gaussiansmooth3d(combined, options.phase_hp_sigma; mask, dims=1:2)
    save(combined, "filteredphase")
    return combined
end

# returns B0 in [Hz] if TEs in [ms]
combine_phase(unwrapped::AbstractArray{T,3}, mag, TEs; type=:phase_snr) where T = copy(unwrapped) # one echo
function combine_phase(unwrapped::AbstractArray{T,4}, mag, TEs; type=:phase_snr) where T
    # every weighting with a static type, all return the same type
    type == :phase_snr && return calculateB0_unwrapped(unwrapped, mag, TEs, Val(:phase_snr))
    type == :phase_var && return calculateB0_unwrapped(unwrapped, mag, TEs, Val(:phase_var))
    type == :average && return calculateB0_unwrapped(unwrapped, mag, TEs, Val(:average))
    type == :TEs && return calculateB0_unwrapped(unwrapped, mag, TEs, Val(:TEs))
    type == :mag && return calculateB0_unwrapped(unwrapped, mag, TEs, Val(:mag))
    type == :simulated_mag && return calculateB0_unwrapped(unwrapped, mag, TEs, Val(:simulated_mag))
    error("The phase weighting option '$type' is not defined!")
end
