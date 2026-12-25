module CLEARSWI

using MriResearchTools
using Statistics

# Baked in at precompile time; include_dependency so a version bump invalidates
# the cache. Read from Project.toml rather than through pkgversion, which returns
# nothing when the package is precompiled with --strip-metadata, as juliac does.
const PKG_VERSION = let toml = joinpath(@__DIR__, "..", "Project.toml")
    include_dependency(toml)
    m = match(r"^version\s*=\s*\"([^\"]+)\""m, read(toml, String))
    m === nothing && error("no version field in $toml")
    VersionNumber(m.captures[1])
end

include("tissue.jl")
include("utility.jl")
include("functions.jl")
include("magnitude_processing.jl")
include("phase_processing.jl")
include("phase_mask_relaxation.jl")
include("simulate_single_echo.jl")
include("cli.jl")

# The reference for the method this package implements, registered next to the
# code that implements it, and the version for the provenance record, which a
# compiled program cannot look up. The registry lives in MriResearchTools.
function __init__()
    register_version!(@__MODULE__, PKG_VERSION)
    register_citation!(:clearswi,
        """Eckstein, K., Bachrata, B., Hangel, G., Widhalm, G., Enzinger, C., Barth, M., Trattnig, S., Robinson, S.D., 2021.
           Improved susceptibility weighted imaging at ultra-high field using bipolar multi-echo acquisition and optimized image processing: CLEAR-SWI.
           NeuroImage 237, 118175.
           https://doi.org/10.1016/j.neuroimage.2021.118175""";
        label = "CLEAR-SWI")
end

export calculateSWI,
    createMIP,
    createIntensityProjection,
    intensityprojection_header,
    saveconfiguration,
    Data,
    Options,
    savenii,
    readmag,
    readphase,
    clearswi_main

"""
    CLEARSWI.dir(path...)
Construct a path relative to SWI root.
# Example
```julia
julia> CLEARSWI.dir("test","data","small","Mag.nii")
"/home/korbinian90/.julia/dev/CLEARSWI/test/data/small/Mag.nii"
```
"""
dir(path...) = joinpath(dirname(@__DIR__), path...)

end
