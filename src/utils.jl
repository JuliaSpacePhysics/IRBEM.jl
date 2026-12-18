const BADDATA = -1.0e31 # IRBEM's output fill value
const MAGINPUT_MISSING = -9999.0
const MAGINPUT_FIELDS = fieldnames(MagInput) # rows 1-17 of IRBEM's maginput(25, ntime); rows 18-25 are reserved

_nan(x::Float64) = x == BADDATA ? NaN : x
_nan(x::Array{Float64}) = map!(_nan, x, x)
_nan(x::Ref) = _nan(x[])
_nan(x) = x

_squeeze(x::AbstractVector) = only(x)
_squeeze(x::AbstractArray) = dropdims(x; dims = ndims(x))

# A scalar time gives single-point outputs, whatever the number of points
_output(nt, single) = single ? map(_squeeze ∘ _nan, nt) : map(_nan, nt)

_out(p, dims...) = Array{Float64}(undef, dims..., p.ntime)

"""
    prepare_irbem(args...; kw...) -> (p, single)

Convert user inputs into the `(ntime, kext, options, sysaxes, iyear, idoy, ut, x1, x2, x3, maginput)`
arguments shared by IRBEM routines, as a `NamedTuple` `p` in that order.
`single` is `true` when `time` is a scalar.
"""
function prepare_irbem(time, x, maginput = (;); coord = nothing, kext = OPQ77, options = (0, 0, 0, 0, 0))
    (x1, x2, x3), sysaxes = _loc(x, coord)
    iyear, idoy, ut = decompose_time(time)
    n = length(ut)
    n == length(x1) == length(x2) == length(x3) ||
        throw(DimensionMismatch("got $n time(s) and position component lengths $(length(x1)), $(length(x2)), $(length(x3))"))
    p = (;
        ntime = Int32(n), kext = parse_kext(kext), options = prepare_options(options), sysaxes = Int32(sysaxes),
        iyear, idoy, ut, x1, x2, x3, maginput = prepare_maginput(maginput, n),
    )
    return p, !(time isa AbstractVector)
end

# `(components, sysaxes)` of raw positions in system `coord`; typed positions in IRBEMGeoCotransExt
_loc(x, coord) = prepare_loc(x), coord_sys(something(coord, "GDZ"))

# Inputs at point `i`, for IRBEM's single-point routines
function _point(p, i)
    return (
        p.kext, p.options, p.sysaxes, Ref(p.iyear, i), Ref(p.idoy, i), Ref(p.ut, i),
        Ref(p.x1, i), Ref(p.x2, i), Ref(p.x3, i), Ref(p.maginput, 25 * (i - 1) + 1),
    )
end

# Point `i` of an output whose last dimension indexes points
_at(x::Array, i) = Ref(x, stride(x, ndims(x)) * (i - 1) + 1)

# Call IRBEM's single-point routine `f!` at each point
function _each_point!(f!, p, extra, nt)
    for i in 1:p.ntime
        f!(_point(p, i)..., extra..., map(x -> _at(x, i), nt)...)
    end
    return nt
end

function _single((p, _))
    p.ntime == 1 || throw(ArgumentError("expected a single time and position, got $(p.ntime); broadcast over points instead"))
    return _point(p, 1)
end

function decompose_time_s(dt::DateTime)
    iyear = Int32(year(dt))
    idoy = Int32(dayofyear(dt))
    ut = Float64(hour(dt) * 3600 + minute(dt) * 60 + second(dt) + millisecond(dt) / 1000)
    return iyear, idoy, ut
end

decompose_time_s(dt) = decompose_time_s(DateTime(dt))

function decompose_time(ts::Union{AbstractVector, Tuple})
    n = length(ts)
    iyear = Vector{Int32}(undef, n)
    idoy = Vector{Int32}(undef, n)
    ut = Vector{Float64}(undef, n)
    for (i, t) in enumerate(ts)
        iyear[i], idoy[i], ut[i] = decompose_time_s(t)
    end
    return iyear, idoy, ut
end

decompose_time(t) = decompose_time((t,))

_vecf(x::Number) = [Float64(x)]
_vecf(x) = convert(Vector{Float64}, x)

prepare_loc(x1, x2, x3) = (_vecf(x1), _vecf(x2), _vecf(x3))
function prepare_loc(x)
    length(x) == 3 || throw(DimensionMismatch("a position must have 3 components, got $(length(x))"))
    return prepare_loc(x[1], x[2], x[3])
end
function prepare_loc(x::AbstractMatrix)
    size(x, 1) == 3 || throw(DimensionMismatch("positions must be a 3×n matrix, got size $(size(x))"))
    return prepare_loc(view(x, 1, :), view(x, 2, :), view(x, 3, :))
end
prepare_loc(x::AbstractVector{<:Union{AbstractVector, Tuple}}) = prepare_loc(getindex.(x, 1), getindex.(x, 2), getindex.(x, 3))

function prepare_options(options)
    length(options) == 5 || throw(ArgumentError("options must have 5 elements, got $(length(options))"))
    # A fresh copy: some routines (e.g. landi2lstar) overwrite `options`
    return collect(Int32, options)
end

"""
    prepare_maginput(maginput, n)

Build IRBEM's 25×n `maginput` array from a `MagInput`, `NamedTuple` or `AbstractDict`.
Each value is a scalar (repeated for every point) or a vector of length `n`.
"""
function prepare_maginput(maginput, n)
    out = fill(MAGINPUT_MISSING, 25, n)
    for (k, v) in _pairs(maginput)
        i = findfirst(==(Symbol(k)), MAGINPUT_FIELDS)
        isnothing(i) && throw(ArgumentError("Unknown magnetic field input $k. Valid inputs are $(join(MAGINPUT_FIELDS, ", "))"))
        out[i, :] .= v
    end
    return out
end

_pairs(m::MagInput) = (f => getfield(m, f) for f in MAGINPUT_FIELDS)
_pairs(m) = pairs(m)

parse_kext(kext::Integer) = Int32(kext)
parse_kext(kext::ExternalFieldModel) = Int32(kext)
const _EXT_MODELS = uppercase.(string.(instances(ExternalFieldModel)))
function parse_kext(kext)
    idx = findfirst(==(uppercase(string(kext))), _EXT_MODELS)
    isnothing(idx) && throw(ArgumentError("Unknown external field model: $kext. Valid models are $(join(instances(ExternalFieldModel), ", "))"))
    return Int32(idx - 1)
end

# Position gives IRBEM's `sysaxes` code (0-based)
const SYSAXES = ("GDZ", "GEO", "GSM", "GSE", "SM", "GEI", "MAG", "SPH", "RLL", "HEE", "HAE", "HEEQ", "TOD", "J2000", "TEME")

# IRBEM `sysaxes` code of a coordinate system name (case-insensitive)
function coord_sys(name::Union{AbstractString, Symbol})
    idx = findfirst(==(uppercase(String(name))), SYSAXES)
    isnothing(idx) && throw(ArgumentError("Unknown coordinate system: $name. Choose from $(join(SYSAXES, ", "))."))
    return Int32(idx - 1)
end

function clean_posit!(posit::Array{T, 3}, Blocal::Matrix{T}, Nposit) where {T}
    for (i, n) in enumerate(Nposit)
        posit[:, (n + 1):end, i] .= T(NaN)
        Blocal[(n + 1):end, i] .= T(NaN)
    end
    return
end
