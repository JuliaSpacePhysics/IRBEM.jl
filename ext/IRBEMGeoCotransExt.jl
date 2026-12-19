module IRBEMGeoCotransExt

using IRBEM: IRBEM, coord_sys, prepare_loc, _coord_trans
using GeoCotrans: AbstractPoint, FrameVector, GeodeticPoint, SphericalPoint, frame, sph2car

const Tagged = Union{FrameVector, AbstractPoint}

# IRBEM `sysaxes` code and components
_irbem(x::FrameVector) = coord_sys(Symbol(frame(x))), NTuple{3, Float64}(x)
_irbem(x::SphericalPoint) = coord_sys(Symbol(frame(x))), NTuple{3, Float64}(sph2car(x))
_irbem(x::GeodeticPoint) = Int32(0), NTuple{3, Float64}((x.alt, x.lat, x.lon))

IRBEM._loc(x::Tagged, coord) = IRBEM._loc([x], coord)
function IRBEM._loc(x::AbstractVector{<:Tagged}, coord)
    isnothing(coord) || throw(ArgumentError("`coord` is given by the type of the positions"))
    ps = map(_irbem, x)
    sys = unique(first.(ps))
    length(sys) == 1 || throw(ArgumentError("positions must share one coordinate system, got $(length(sys))"))
    return prepare_loc(last.(ps)), only(sys)
end

function IRBEM._geo(x::Tagged, t)
    sys, r = _irbem(x)
    return sys == 1 ? Ref(r) : _coord_trans(sys, Int32(1), t, collect(r))
end

end
