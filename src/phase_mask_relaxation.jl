# Soft relaxation of the phase mask: where the phase is unreliable, the mask is blended
# toward its value at zero phase, f <- f0 + w * (f - f0). w = 1 keeps the phase mask,
# w = 0 shows the magnitude only. Blending to f0 rather than 1 lets a relaxed region match
# the surrounding tissue instead of turning bright.
#
# w = max(w_vq, w_keepdark):
#   w_vq       low where the smoothed voxel quality is low (unreliable phase near air-tissue
#              interfaces, which the tanh mask otherwise saturates dark)
#   w_keepdark high where the bias-normalised magnitude is low, so genuine signal dropout
#              (e.g. hemosiderin) stays dark
# :balanced and :extentgated relax only where the darkness of the phase mask is spatially
# extended, which keeps small isolated findings such as veins and microbleeds.
# :extentgated additionally drops the magnitude protection where the low magnitude is
# extended, which also relaxes larger focal low-signal lesions.

const PHASE_MASK_RELAXATION_MODES = (:off, :balanced, :strong, :extentgated)

const RELAX_DISPLAY_MASK_MM, RELAX_DISPLAY_MASK_THRESHOLD = 2.0, 0.15
const RELAX_VQ_MM, RELAX_VQ_LO, RELAX_VQ_HI = 1.5, 0.35, 0.65
const RELAX_BIAS_MM, RELAX_MAG_LO, RELAX_MAG_HI = 7.5, 0.40, 0.65
const RELAX_DENS_MM, RELAX_DENS_LO, RELAX_DENS_HI = 3.0, 0.10, 0.35
const RELAX_DARK_LEVEL = 0.5
const RELAX_W_MM = 1.0

function check_phase_mask_relaxation(options)
    mode = options.phase_mask_relaxation
    mode in PHASE_MASK_RELAXATION_MODES || error("phase_mask_relaxation must be one of $PHASE_MASK_RELAXATION_MODES, got $mode")
    mode == :off && return
    options.phase_mask == :voxelquality || error("phase_mask_relaxation=:$mode needs phase_mask=:voxelquality, got $(options.phase_mask)")
    options.phase_scaling_type in (:tanh, :negativetanh, :symmetrictanh) ||
        error("phase_mask_relaxation=:$mode needs phase_scaling_type :tanh, :negativetanh or :symmetrictanh, got $(options.phase_scaling_type)")
end

# value of the phase mask at zero phase
relaxation_neutral_level(phase_scaling_type) = phase_scaling_type == :symmetrictanh ? tanh(1.0) : (1 + tanh(1.0)) / 2

relax_ramp(x, lo, hi) = clamp((x - lo) / (hi - lo), 0, 1)

function smooth_mm(image, mm, header, smooth_dims; mask=nothing)
    sigma = mm ./ header.pixdim[2:4]
    if smooth_dims == :xy
        return gaussiansmooth3d(image, [sigma[1], sigma[2], 0]; mask, dims=1:2)
    end
    return gaussiansmooth3d(image, sigma; mask, dims=1:3)
end

"""
    relax_phasemask!(swiphase, data, weights, options) -> w or nothing

Applies `options.phase_mask_relaxation` to the tanh phase mask `swiphase` in place.
`weights` is the voxel quality from `getphasemask`. Returns the relaxation weight `w`,
or `nothing` for `:off`.
"""
function relax_phasemask!(swiphase, data, weights, options)
    mode = options.phase_mask_relaxation
    mode == :off && return nothing
    smooth(image, mm; mask=nothing) = smooth_mm(image, mm, data.header, options.phase_mask_smooth_dims; mask)

    vq = Float64.(weights)
    mask = smooth(vq, RELAX_DISPLAY_MASK_MM) .> RELAX_DISPLAY_MASK_THRESHOLD
    # local fraction of `binary` in the mask, 0 where the mask is out of reach
    function density(binary)
        d = smooth(Float64.(binary), RELAX_DENS_MM; mask)
        d[.!isfinite.(d)] .= 0
        return relax_ramp.(d, RELAX_DENS_LO, RELAX_DENS_HI)
    end

    w_vq = relax_ramp.(smooth(vq, RELAX_VQ_MM), RELAX_VQ_LO, RELAX_VQ_HI)

    mag = Float64.(view(data.mag, :, :, :, 1))
    bias = smooth(mag, RELAX_BIAS_MM; mask)
    bias[.!isfinite.(bias)] .= Inf
    norm_mag = mag ./ max.(bias, eps())
    w_keepdark = 1 .- relax_ramp.(norm_mag, RELAX_MAG_LO, RELAX_MAG_HI)
    w_keepdark[.!mask] .= 0
    if mode == :extentgated
        w_keepdark .*= 1 .- density(norm_mag .< RELAX_MAG_LO)
    end

    w = max.(w_vq, w_keepdark)
    if mode in (:balanced, :extentgated)
        dark = isfinite.(swiphase) .& (swiphase .< RELAX_DARK_LEVEL)
        w .= 1 .- (1 .- w) .* density(dark)
    end

    # a single non-finite value would spread in the smoothing
    w[.!isfinite.(w) .| .!mask] .= 1
    w = clamp.(smooth(w, RELAX_W_MM), 0, 1)
    w[.!isfinite.(w)] .= 1

    f0 = relaxation_neutral_level(options.phase_scaling_type)
    swiphase .= clamp.(f0 .+ w .* (swiphase .- f0), 0, 1)
    return w
end
