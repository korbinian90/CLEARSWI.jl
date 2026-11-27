function CLEARSWI.clearswi_main(args; version=package_version(CLEARSWI))
    settings = getargs(args, version)
    if isnothing(settings) return end
    
    writedir = settings["output"]
    filename = "clearswi"
    # ".nii.gz" as well as ".nii", which is what romeo has always accepted here.
    # Matching only ".nii$" meant "-o out.nii.gz" was taken for a directory name
    # and produced out.nii.gz/clearswi.nii.
    if endswith(writedir, ".nii") || endswith(writedir, ".nii.gz")
        filename = basename(writedir)
        writedir = dirname(writedir)
    end

    if !isnothing(settings["phase"]) && (endswith(settings["phase"], ".gz") || endswith(settings["magnitude"], ".gz"))
        settings["no-mmap"] = true
    end

    mkpath(writedir)
    if !isnothing(settings["writesteps"]) mkpath(settings["writesteps"]) end

    mag = readmag(settings["magnitude"]; mmap=!settings["no-mmap"])
    hdr = CLEARSWI.MriResearchTools.header(mag)
    if isnothing(settings["qsm-input"])
        phase = readphase(settings["phase"]; mmap=(!settings["no-mmap"] && !settings["fix-ge-phase"]), rescale=!settings["no-phase-rescale"], fix_ge=settings["fix-ge-phase"])
        qsm = settings["qsm"]
    else
        # use qsm instead of phase
        phase = readmag(settings["qsm-input"]; mmap=!settings["no-mmap"])
        qsm = :input
    end
    settings["fix-ge-phase"] && savenii(collect(phase), "corrected_GE_phase", settings["writesteps"], hdr)
    neco = size(mag, 4)

    ## Echoes for unwrapping
    echoes = try
        getechoes(settings, neco)
    catch y
        if isa(y, BoundsError)
            error("echoes=$(join(settings["echoes"], " ")): specified echo out of range! Number of echoes is $neco")
        else
            error("echoes=$(join(settings["echoes"], " ")) wrongly formatted!")
        end
    end
    settings["verbose"] && println("Echoes are $echoes")
    
    TEs = getTEs(settings, neco, echoes)
    settings["verbose"] && println("TEs are $TEs")

    ## Error messages
    if 1 < length(echoes) && length(echoes) != length(TEs)
        error("Number of chosen echoes is $(length(echoes)) ($neco in .nii data), but $(length(TEs)) TEs were specified!")
    end

    # Written here rather than before loading, so the record holds the resolved
    # echo times and echo count instead of only the raw arguments, and so the
    # citation list can depend on them.
    settings["resolved-echo-times"] = TEs
    settings["resolved-echoes"] = echoes
    settings["number-of-echoes"] = neco
    saveconfiguration(writedir, settings, args, version)
    
    echoes = getechoes(settings, neco)
    if echoes != 1:neco
        if isnothing(settings["qsm-input"])
            phase = phase[:,:,:,echoes]
        else
            phase = phase[:,:,:,1] # force 3D array for qsm-input
        end
        mag = mag[:,:,:,echoes]
        settings["verbose"] && println("Selecting echoes $echoes")
    end

    data = Data(mag, phase, hdr, TEs)
    mag_combine =   if settings["mag-combine"][1] == "SNR"
                        :SNR
                    elseif settings["mag-combine"][1] == "average"
                        :average
                    elseif settings["mag-combine"][1] == "echo"
                        :echo => parse(Int, last(settings["mag-combine"]))
                    elseif settings["mag-combine"][1] == "SE"
                        :SE => parse(Float32, last(settings["mag-combine"]))
                    else
                        error("The setting for mag-combine is not valid: $(settings["mag-combine"])")
                    end
    mag_sens =  if settings["mag-sensitivity-correction"] == "on"
                    nothing
                elseif settings["mag-sensitivity-correction"] == "off"
                    [1]
                elseif isfile(settings["mag-sensitivity-correction"])
                    settings["mag-sensitivity-correction"]
                else
                    error("The setting for mag-sensitivity-correction is not valid: $(settings["mag-sensitivity-correction"])")
                end
    mag_softplus =  if settings["mag-softplus-scaling"] == "on"
                        true
                    elseif settings["mag-softplus-scaling"] == "off"
                        false
                    else
                        error("The setting for mag-softplus-scaling is not valid: $(settings["mag-softplus-scaling"])")
                    end
    phase_unwrap = Symbol(settings["unwrapping-algorithm"])
    phase_hp_sigma = MriResearchTools.ROMEO.parse_array(settings["filter-size"])
    settings["filter-size"] = phase_hp_sigma
    phase_scaling_type = Symbol(settings["phase-scaling-type"])
    phase_scaling_strength = try parse(Int, settings["phase-scaling-strength"]) catch; parse(Float32, settings["phase-scaling-strength"]) end
    writesteps = settings["writesteps"]
    
    if !isnothing(settings["qsm-mask"])
        qsm_mask = readmag(settings["qsm-mask"]) .!= 0
    else
        qsm_mask = nothing
    end

    # CLEAR-SWI Viewer recompute inputs are written to the output directory alongside the
    # regular outputs whenever --writesteps is set (writesteps itself keeps its full
    # diagnostic dump). viewer_dir triggers the extra saves inside calculateSWI.
    viewer_dir = isnothing(writesteps) ? nothing : writedir

    options = Options(;mag_combine, mag_sens, mag_softplus, phase_unwrap, phase_hp_sigma, phase_scaling_type, phase_scaling_strength, writesteps, qsm, qsm_mask=qsm_mask, viewer_dir)

    if !isnothing(viewer_dir)
        # aspireM: the 4D per-echo input magnitude (echoes actually used).
        CLEARSWI.savenii_out(data.mag, "aspireM", viewer_dir, hdr)
        # settings_swi.txt marks writedir as a CLEAR-SWI.jl folder for the viewer's classifier.
        # Qualified: ClearswiApp also defines a 4-arg saveconfiguration (see argparse.jl).
        CLEARSWI.saveconfiguration(options, writedir)
    end

    swi = calculateSWI(data, options)
    mip = createIntensityProjection(swi, minimum, parse(Int, settings["mip-slices"]))

    CLEARSWI.savenii_out(swi, filename, writedir, hdr)
    CLEARSWI.savenii_out(mip, "mip", writedir, hdr)

    return 0
end
