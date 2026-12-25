"""
    calculateSWI(data::Data, options::Options=Options())

Returns the calculated SWI using 'data' and 'options'.

# Examples
```julia-repl
julia> TEs = [4,8,12]
julia> data = Data(mag, phase, header(mag), TEs);
julia> swi = calculateSWI(data);
```
# With Options
$(@doc Options)

# Examples
```julia-repl
julia> TEs = [4,8,12]
julia> data = Data(mag, phase, header(mag), TEs);
julia> options = Options(phase_hp_sigma=[10,10,5], mag_softplus=false)
julia> swi = calculateSWI(data, options);
```
"""
function calculateSWI(data::Data, options::Options=Options())
    check_phase_mask_relaxation(options) # before the magnitude processing
    multiply_parts(getswimag(data, options), getswiphase(data, options))
end
# Each part is Float32 or Float64, depending on the options. A function barrier rather
# than a broadcast in place, so that every combination is compiled with static types.
multiply_parts(swimag, swiphase) = swimag .* swiphase

"""
    createMIP(S::AbstractArray{<:Number,3}, d=7)

Creates minimum intensity projection of `S` over `d` slices.

# Examples
```julia-repl
julia> TEs = [4,8,12]
julia> data = Data(mag, phase, header(mag), TEs);
julia> swi = calculateSWI(data);
julia> mip = createMIP(swi);
```

See also [`createIntensityProjection`](@ref)
"""
createMIP(S::AbstractArray{<:Number,3}, d=7) = createIntensityProjection(S, minimum, d)


"""
    createIntensityProjection(S::AbstractArray{T,3}, func, d=7) where T

Calculates an intensity projection over the 3rd dimension of `S` with the function `func` over `d` slices.
Good function are `minimum`, `maximum`, `mean`, `std`, ...

# Examples
```julia-repl
julia> using Statistics
julia> a = rand(Float64, (64,64,20))
julia> createIntensityProjection(a, std)
```
"""
function createIntensityProjection(S::AbstractArray{T,3}, func, d=7) where T
    [func(S[x,y,z:z+d-1]) for x in axes(S,1), y in axes(S,2), z in 1:size(S,3)-d+1]
end

"""
    intensityprojection_header(header, d=7)

Copy of the NIfTI `header` for the result of [`createIntensityProjection`](@ref) over `d` slices: the origin is
moved by (d-1)/2 slices along the third axis, so that each slab sits at the centre of the slices it covers.
"""
function intensityprojection_header(header, d=7)
    hdr = copy(header)
    s = (d - 1) / 2
    if hdr.qform_code > 0
        b, c, q = hdr.quatern_b, hdr.quatern_c, hdr.quatern_d
        a = sqrt(max(0, 1 - b^2 - c^2 - q^2))
        dz = hdr.pixdim[1] < 0 ? -hdr.pixdim[4] : hdr.pixdim[4]
        hdr.qoffset_x += s * dz * (2b*q + 2a*c)
        hdr.qoffset_y += s * dz * (2c*q - 2a*b)
        hdr.qoffset_z += s * dz * (a^2 + q^2 - c^2 - b^2)
    end
    if hdr.sform_code > 0
        shift(row) = (row[1], row[2], row[3], row[4] + s * row[3])
        hdr.srow_x, hdr.srow_y, hdr.srow_z = shift(hdr.srow_x), shift(hdr.srow_y), shift(hdr.srow_z)
    end
    return hdr
end
