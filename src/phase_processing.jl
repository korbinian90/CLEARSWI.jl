function getswiphase(data, options)
    mask, weights = getphasemask(data, options)
    savenii(mask, "maskforphase", options.writesteps, data.header)
    combined = getcombinedphase(data, options, mask)
    # the masked high pass is 0/0 in lines without mask voxels; 0 is the neutral field.
    # Before the viewer export, so the viewer recomputes from the field the SWI uses
    combined[.!isfinite.(combined)] .= 0
    # Viewer recompute inputs. The tanh mask is
    # `(1 + tanh(1 - field/m))/2`, and `m` is a weighted median of |field| over `mask`,
    # weighted by `weights` -- a whole-volume reduction, which a voxelwise consumer is
    # allowed to run itself, but only if it has all three arrays. So export the field,
    # the weights and the mask, not just the field.
    #
    #   filtered_phase  the unwrapped + echo-combined + high-pass-filtered field. Saved
    #                   before createphasemask! mutates it in place.
    #   voxelquality    `weights`, the RAW clamped ROMEO voxelquality. This is the tanh
    #                   median's weight, and it is deliberately NOT the smoothed map the
    #                   mask is thresholded from -- exporting the smoothed one would give a
    #                   consumer a different scale. Under phase_mask=:robustmask it is the
    #                   binary mask.
    #   estimator_mask  `mask`, the 0.40 threshold of the 2 mm-smoothed voxelquality, or the
    #                   robustmask. It is the support of the median AND the high-pass seed.
    savenii_out(combined, "filtered_phase", options.viewer_dir, data.header)
    savenii_out(weights, "voxelquality", options.viewer_dir, data.header)
    # Float32, not the BitArray: savenii needs a numeric element type, and a consumer
    # reading it as 0/1 floats needs no type handling of its own.
    savenii_out(Float32.(mask), "estimator_mask", options.viewer_dir, data.header)
    swiphase = createphasemask!(combined, mask, options.phase_scaling_type, options.phase_scaling_strength; weights=weights)
    savenii(swiphase, "swiphase", options.writesteps, data.header)
    return swiphase
end

# Returns (mask, weights). `mask` (binary) seeds the high-pass smoother as before.
# `weights` is the continuous voxelquality used to weight the tanh-scale estimate in
# createphasemask!: veins, border, out-of-brain and pathology are all low voxelquality,
# so weighting by it makes the scale depend only on trustworthy tissue (no hard threshold).
# :robustmask uses the binary mask as weights.
function getphasemask(data, options; threshold=0.4)
    if options.phase_mask == :voxelquality
        vq = getvoxelquality(data)
        vq[.!isfinite.(vq)] .= 0
        savenii(vq, "vq", options.writesteps, data.header)
        sigma_vox = 2 ./ data.header.pixdim[2:4]   # 2 mm smoothing, expressed in voxels
        smooth = smooth_voxelquality(vq, sigma_vox, options.phase_mask_smooth_dims)
        savenii(smooth, "smooth", options.writesteps, data.header)
        mask = smooth .> threshold
        savenii(mask, "vq_mask", options.writesteps, data.header)
        weights = clamp.(vq, 0, 1)
    elseif options.phase_mask == :robustmask
        mask = robustmask(view(data.mag,:,:,:,1))
        weights = Float64.(mask)
    else
        error("phase_mask must be :voxelquality or :robustmask, got $(options.phase_mask)")
    end
    return mask, weights
end

# ROMEO voxelquality from the first echo; multi-echo additionally uses the second
# echo + TEs for the temporal term.
# :romeo6 weights use the magnitude as well, removing ghosts better
function getvoxelquality(data)
    if size(data.phase, 4) == 1
        return romeovoxelquality(view(data.phase, :, :, :, 1); mag=view(data.mag, :, :, :, 1), weights=:romeo6)
    end
    return romeovoxelquality(data.phase; TEs=data.TEs, mag=data.mag, weights=:romeo6)
end

# Smooth the voxelquality map before thresholding it into the binary mask.
#
# :xyz smooths the whole volume in 3-D; :xy smooths each slice in-plane only. On an
# anisotropic protocol (e.g. 6.875 x 6.875 x 1.5 mm, where 2 mm is 1.33 slices but only
# 0.29 in-plane voxels) the two give materially different masks.
#
# :xy zeroes the through-slice sigma AND restricts the smoother to
# dims 1:2. The two are equivalent, not belt-and-braces: getboxsizes(0, n) gives
# wideal = sqrt(12*0/n + 1) = 1, hence wl = 1 and m = n, so every one of the n boxes has
# width 1; gaussiansmooth3d! skips any box with `bsize < 3`, so a zero sigma is exactly
# "leave this axis alone". Passing dims=1:2 as well makes the intent explicit at the call
# site instead of resting on that box-size arithmetic.
function smooth_voxelquality(vq, sigma_vox, smooth_dims)
    if smooth_dims == :xyz
        return gaussiansmooth3d(vq, sigma_vox)
    elseif smooth_dims == :xy
        return gaussiansmooth3d(vq, [sigma_vox[1], sigma_vox[2], 0]; dims=1:2)
    end
    error("phase_mask_smooth_dims must be :xyz or :xy, got $smooth_dims")
end

"""
    WEIGHTED_MEDIAN_CALIB

Calibration constant that puts the voxelquality-weighted tanh scale on the same footing as the
plain positive median used up to v1.6.1, so that `phase_scaling_strength` keeps its meaning.

The two estimators measure different statistics: the plain version takes the median of the
POSITIVE field, the weighted version the vq-weighted median of `abs(field)`. Folding the
negative half in makes the weighted statistic systematically smaller, so at equal strength it
would over-saturate. Dividing by this constant restores comparable absolute contrast.

The constant lives here rather than in the default `phase_scaling_strength` on purpose: a
changed default would only help users who do not pass `strength` explicitly, whereas this
keeps `strength=4` (and every other value) meaning what it meant before.

Value is the median ratio over the three datasets currently available: 0.785 (7T),
0.897 (3T), 0.709 (a second 3T dataset). The 0.709-0.897 spread is the OLD
estimator's instability showing through, so no single constant can match it per dataset;
expect roughly +-12% residual on `m`. Re-pin if a larger set becomes available.
"""
const WEIGHTED_MEDIAN_CALIB = 0.785

# Weighted median: the value v at which the cumulative weight reaches half the total.
# Robust (high breakdown) and scale-equivariant; falls back to the unweighted median
# if no usable weights are given.
function weighted_median(x::AbstractVector, w::AbstractVector)
    p = sortperm(x)
    xs = x[p]; ws = w[p]
    # Float64 whatever the weights: a Float32 sum stops growing at 2^24, beyond which
    # the half-total is never reached on a large mask
    total = sum(Float64, ws)
    total <= 0 && return median(x)
    half = total / 2
    acc = 0.0
    @inbounds for i in eachindex(xs)
        acc += ws[i]
        acc >= half && return xs[i]
    end
    return xs[end]
end

# The raw tanh scale, before the strength is applied
function tanh_scale(swiphase, mask, weights)
    # Robust, scale-equivariant tanh scale: weighted median of |phase| inside the mask.
    # Veins, border, out-of-brain and pathology are all low voxelquality, so they are
    # softly down-weighted; m reflects only trustworthy tissue and stays stable
    # regardless of the exact mask extent. Because it scales linearly with the phase,
    # the strength parameter sets a consistent vein contrast for any phase scaling.
    #
    # `mask` is essential here. Without it the selection is the whole volume wherever
    # voxelquality happens to be non-zero, which measured 78% out-of-brain on one 3T
    # case and 50% on another. That made the estimate depend on how much air happened
    # to be in the FOV, destroying exactly the mask-independence the weighting exists
    # to provide.
    sel = mask .& isfinite.(swiphase) .& isfinite.(weights) .& (weights .> 0)
    return weighted_median(abs.(swiphase[sel]), weights[sel]) / WEIGHTED_MEDIAN_CALIB
end

# Rescales the phase of one sign so that its 1% and 99% quantiles inside the mask, as for
# the tanh scale, map to a and b. Clamped to [0, 1], so voxels beyond the in-mask range
# (air, tails) stay in the range of the phase mask. Without in-mask voxels of that sign,
# the quantiles come from all of them.
function rescale_in_mask(phase, mask, a, b)
    isempty(phase) && return phase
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
        # one assignment: a variable the closure captures and that is assigned
        # twice would have no static type
        m = tanh_scale(swiphase, mask, weights) * (10 / phase_scaling_strength)
        f(x) = (1 + tanh(1 - x/m)) / 2
        if symmetric
            # the darkening of the positive and the negative tanh added: both phase signs darken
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

    error("Unwrapping $(options.phase_unwrap) ($(typeof(options.phase_unwrap))) not defined!")
end

function qsm_contrast(data, options, save)
    vsz = data.header.pixdim[2:4]
    TEs = to_dim(data.TEs, 4)
    mask = options.qsm_mask
    
    if isnothing(mask)
        mask = qsm_mask_filled(data.phase[:,:,:,1])
    end

    combined = qsm_romeo_B0(data.phase, data.mag, mask, TEs, vsz, B0=3; gpu=options.gpu, save, iterations=800, erosions=0)
    save(combined, "qsm_romeo_B0")
    combined = high_pass_qsm(combined, options, mask, save)
    return combined
end

function high_pass_qsm(qsm, options, mask, save)
    qsm .-= gaussiansmooth3d(qsm, options.phase_hp_sigma; mask, dims=1:2)
    save(qsm, "filteredphase")
    return qsm
end

function _laplacian_unwrap_func(options)
    kind = options.phase_unwrap_kernel
    if kind === :dct
        return p -> laplacianunwrap(p)
    elseif kind === :fft
        # TODO(z_weight): laplacianunwrap_fft defaults to z_weight=1 (isotropic z
        # coupling), which over-weights the through-slice term for anisotropic
        # thick-slice SWI. The geometry-optimal weight is (in-plane/slice spacing)^2
        # = (pixdim_xy/pixdim_z)^2 (~0.06-0.16 for typical SWI; only the in-plane:z
        # ratio matters, the operator scale cancels in the unwrap). To wire it up,
        # thread pixdim from data.header into here and call laplacianunwrap_fft(p, zw).
        # Irrelevant for the 2D :laplacianslice path (no through-slice term). Validate z_weight in
        # {0, auto, 1} on real anisotropic data before changing the default.
        return p -> laplacianunwrap_fft(p)
    else
        error("phase_unwrap_kernel must be :dct or :fft, got $kind")
    end
end

function laplacian_combine(data, options, mask, save)
    TEs = to_dim(data.TEs, 4)
    unwrap_func = _laplacian_unwrap_func(options)
    unwrapped = similar(data.phase)
    for iEco in axes(data.phase, 4)
        unwrapped[:,:,:,iEco] .= unwrap_func(view(data.phase,:,:,:,iEco))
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
    TEs = to_dim(data.TEs, 4)
    unwrap_func = _laplacian_unwrap_func(options)
    unwrapped = similar(data.phase)
    lapunwrapped = similar(data.phase)
    for iEco in axes(data.phase, 4), iSlc in axes(data.phase, 3)
        unwrapped[:,:,iSlc,iEco] .= unwrap_func(view(data.phase,:,:,iSlc,iEco))
        lapunwrapped[:,:,iSlc,iEco] .= unwrapped[:,:,iSlc,iEco]   # DIAG: pre-HP laplacian unwrap
        smoothed = gaussiansmooth3d(unwrapped[:,:,iSlc,iEco], options.phase_hp_sigma; mask=view(mask, :, :, iSlc), dims=1:2)
        unwrapped[:,:,iSlc,iEco] .-= smoothed
    end
    combined = combine_phase(unwrapped, data.mag, TEs; type=options.phase_combine)
    save(lapunwrapped, "lapunwrapped")
    save(unwrapped, "unwrappedphase")
    save(combined, "combinedphase")
    return combined
end

function romeo_combine(data, options, mask, save)
    TEs = to_dim(data.TEs, 4)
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
    return calculateB0_unwrapped(unwrapped, mag, TEs, type)
end
