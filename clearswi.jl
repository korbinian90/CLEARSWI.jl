import Pkg
Pkg.activate(@__DIR__)
try
    using CLEARSWI, QuantitativeSusceptibilityMappingTGV
catch
    try
        Pkg.add("CLEARSWI")
    catch LoadError
        println("Skipping CLEARSWI installation, probably local directory used.")
    end
    Pkg.add("QuantitativeSusceptibilityMappingTGV")
    using CLEARSWI, QuantitativeSusceptibilityMappingTGV
end

# an environment from an older clearswi.jl keeps CLEARSWI < 1.9, whose command line needs ArgParse
pkgversion(CLEARSWI) < v"1.9" && error("clearswi.jl needs CLEARSWI 1.9 or newer: run `import Pkg; Pkg.activate(raw\"$(@__DIR__)\"); Pkg.update()` once")

@time msg = clearswi_main(ARGS)
exit(msg)
