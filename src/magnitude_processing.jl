function getswimag(data, options)
    combined_mag = combine_echoes_swi(data.mag, data.TEs, options.mag_combine)
    savenii(combined_mag, "combined_mag", options.writesteps, data.header)
    savenii_out(combined_mag, "combined_mag", options.viewer_dir, data.header)
    swimag = sensitivity_correction(combined_mag, data, options)
    # Viewer recompute pair: export combined_mag (pre-correction) and the corrected mag
    # (post-correction, pre-softplus) regardless of the softplus setting, so the viewer
    # can always recover the sensitivity field from their ratio.
    savenii_out(swimag, "sensitivity_corrected_mag", options.viewer_dir, data.header)
    if options.mag_softplus !== false
        savenii(swimag, "sensitivity_corrected_mag", options.writesteps, data.header)
        swimag = softplus_scaling(swimag, options.mag_softplus)
    end
    savenii(swimag, "swimag", options.writesteps, data.header)
    return swimag
end

function sensitivity_correction(combined_mag, data, options)
    # mag_sens_source: :echo1 (CLEARSWI default, getsensitivity uses echo 1 only) or
    # :rss (estimate from the root-sum-of-squares combined volume).
    if options.mag_sens_source == :rss
        magsource = combined_mag                 # RSS across echoes (== :SNR combine)
        pixdim = data.header.pixdim[2:4]
    else
        magsource = data.mag                     # echo-1 only
        pixdim = getpixdim(data)
    end
    sensitivity = options.mag_sens
    if isnothing(sensitivity)
        sensitivity = getsensitivity(magsource, pixdim)
    elseif sensitivity isa Pair && first(sensitivity) == :sigma_mm
        sensitivity = getsensitivity(magsource, pixdim; sigma_mm=last(sensitivity))
    end
    savenii(sensitivity, "sensitivity", options.writesteps, data.header)
    return combined_mag ./ sensitivity
end
getpixdim(data) = data.header.pixdim[2:(1+ndims(data.mag))]

function combine_echoes_swi(mag, TEs, type)
    if ndims(mag) == 3 # only one echo
        return copy(mag)
    elseif type == :SNR
        return RSS(mag)
    elseif type == :average
        return dropdims(sum(mag; dims=4); dims=4) ./ size(mag, 4)
    elseif type == :last
        return mag[:,:,:,end]
    elseif typeof(type) <: Pair
        type, para = type
        if type == :CNR
            if length(para) == 2
                (w1, w2) = para
                field = :B7T
            else
                (w1, w2, field) = para
            end
            weighting = calculate_cnr_weighting(TEs, w1, w2; field=field)
            return combine_weighted(mag, weighting)
        elseif type == :SE
            TE_SE = para
            return simulate_single_echo_mag(mag, TEs, TE_SE)
        elseif type == :closest
            TE_SE = para
            eco = findmin(abs.(TEs .- TE_SE))[2]
            return mag[:,:,:,eco]
        elseif type == :echo
            return mag[:,:,:,para]
        elseif type == :average
            sel = mag[:,:,:,para]
            return ndims(sel) == 3 ? sel : dropdims(sum(sel; dims=4); dims=4) ./ size(sel, 4)
        end
    end
    throw("ERROR: $type not defined for combination of echoes!")
end

function calculate_cnr_weighting(TEs, w1::Tuple, w2::Tuple; unusedargs...)
    S(TE, w) = w[1] * exp(-TE / w[2])
    w(TE, w1, w2) = S(TE, w1) - S(TE, w2)
    return w.(TEs, Ref(w1), Ref(w2))
end

function calculate_cnr_weighting(TEs, w1, w2; field=:B7T)
    T2s, factor = gettissue_easy(field)
    S(TE, tissue) = factor[tissue] * exp(-TE / T2s[tissue])
    w(TE, w1, w2) = S(TE, w1) - S(TE, w2)
    return w.(TEs, w1, w2)
end

function combine_weighted(mag, w)
    combined = zeros(size(mag)[1:3])
    for ieco in axes(mag, 4)
        combined .+= mag[:,:,:,ieco] .* w[ieco]
    end
    return combined ./ sum(w)
end

function softplus_scaling(mag, para)
    q = estimatequantile(mag, 0.8)
    if para === true
        return softplus.(mag, q/2)
    elseif para isa Number
        return softplus.(mag, para * q)
    elseif para isa Tuple
        return softplus.(mag, para[1] * q, para[2])
    else
        error("wrong input for softplus: got $para")
    end
end

function softplus(val, offset, factor=2)
    f = factor / offset
    # stable implementation
    function sp(x)
        arg = f * (x - offset)
        soft = log(1 + exp(-abs(arg))) + max(0, arg)
        return soft / f
    end
    return sp(val) - sp(0)
end
