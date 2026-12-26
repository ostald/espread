# Distance of electron positions from the gyrocenter line of their primary electron, dipole field.
#
# Without drift: the gyrocenter line is the dipole field line through the start gyrocenter gc0.
# With drift:    the gyrocenter of the primary drifts eastward (∇B + curvature drift), i.e. the field
#                line it sits on turns about the dipole axis by φ(r) on the way down. Rotating a point
#                back by -φ(|p|) and measuring its distance from the field line through gc0 gives the
#                distance from the drifted gyrocenter line (rotation about the dipole axis is a symmetry).
#
# φ(r) is the collision-free value for the primary's start energy and pitch (energy and magnetic
# moment conserved). After the first collisions the real primary drifts differently, so below
# ~200 km this is an approximation. Electrons that mirror: φ stays at its mirror-point value below
# the mirror radius; points on the way up after mirroring are not distinguished from the way down.
#
# Checks (2026-12-25):
# - known perpendicular offsets of 3-100 m at 590/300/100 km recovered to < 1e-9 m
# - 2.5 keV, 20°: drift to the surface 8.925 cm east, as the time integral of the drift (8.926 cm);
#   dr = 100 m vs 10 m: < 0.05% difference, also for mirroring electrons
# - collision-free trace results/r21_collision_free_2026-12-16T18:56:56.132: gyration-averaged
#   gyrocenters are 88.7 mm from the field line at the surface without drift, 0.57 mm with drift
#   (the known 0.6% slower drift from the phase correction of the mover)
# - r23 primaries: start distance = gyroradius m v⊥/(q B0) + 0.412% for all (gyroradius of the
#   discrete Boris orbit with the phase correction)

using LinearAlgebra
include("constants.jl")
include("magnetic_field.jl")   # dipole_field_earth


"""
    DipoleFieldLine(gc0)

Field line of the centred dipole (axis z) through `gc0`: r = L cos²λ in the meridian plane of `gc0`.
"""
struct DipoleFieldLine
    gc0::Vector{Float64}
    L::Float64
    sgn::Float64              # hemisphere: sign of sin λ
    e_mer::Vector{Float64}    # horizontal unit vector from the axis towards gc0 (meridian plane)
end

function DipoleFieldLine(gc0)
    gc0 = collect(Float64.(gc0))
    sλ0 = gc0[3] / norm(gc0)
    ϱ0 = hypot(gc0[1], gc0[2])
    return DipoleFieldLine(gc0, norm(gc0) / (1 - sλ0^2), sign(sλ0), [gc0[1] / ϱ0, gc0[2] / ϱ0, 0.0])
end

# start gyrocenter as in initialize_primary_electron (dipole)
start_gyrocenter(loc_gmag, alt0) = (c.re + alt0) .* [0, cos(loc_gmag[1]), sin(loc_gmag[1])]

# point on the field line at radius rr
function fieldline_point(fl::DipoleFieldLine, rr)
    sλ = fl.sgn * sqrt(1 - rr / fl.L)
    cλ = sqrt(1 - sλ^2)
    return rr .* (cλ .* fl.e_mer .+ [0, 0, sλ])
end

# rotation of p about the dipole axis (z) by φ (eastward positive)
rotate_z(p, φ) = [cos(φ) * p[1] - sin(φ) * p[2], sin(φ) * p[1] + cos(φ) * p[2], p[3]]


"""
    offset_from_fieldline(p, fl; n_iter = 2) -> (d, d_east, d_pol)

Offset of `p` from the field line `fl`, perpendicular to B: distance `d`, and its components towards
east (ẑ × r) and poleward (east × B̂, poleward in the northern hemisphere).
The nearest line point is found from the point at the same radius, moved along the line by the
along-B part of the offset (`n_iter` times). Error for d = 100 m: < 1 µm.
"""
function offset_from_fieldline(p, fl::DipoleFieldLine; n_iter = 2)
    rr = norm(p)
    pfl, b, dv = zeros(3), zeros(3), zeros(3)
    for it in 0:n_iter
        pfl = fieldline_point(fl, rr)
        b = dipole_field_earth(pfl)
        b ./= norm(b)
        dv = p .- pfl
        it < n_iter && (rr = norm(pfl .+ dot(dv, b) .* b))
    end
    d_perp = dv .- dot(dv, b) .* b
    east = cross([0, 0, 1.0], pfl)
    east ./= norm(east)
    pol = cross(east, b)
    d_east, d_pol = dot(d_perp, east), dot(d_perp, pol)
    return hypot(d_east, d_pol), d_east, d_pol
end


"""
    DriftGeometry(fl; dr = 100.0, r_min = c.re)

Field-line quantities for the drift integral, on a radius grid from |gc0| down to `r_min` (step `dr`):
B/B0, the chord length of each cell, and G = (B × ∇|B|)·east / (|B|³ ϱ) (ϱ: distance from the axis).
Independent of the particle: build once per field line.
"""
struct DriftGeometry
    fl::DipoleFieldLine
    r::Vector{Float64}       # descending radius grid, r[1] = |gc0|
    dr::Float64
    bratio::Vector{Float64}  # |B|/|B(gc0)|
    ds::Vector{Float64}      # arc length of cell i (between r[i] and r[i+1])
    G::Vector{Float64}       # at the grid points
end

function DriftGeometry(fl::DipoleFieldLine; dr = 100.0, r_min = c.re)
    r = collect(norm(fl.gc0):-dr:r_min)
    P = [fieldline_point(fl, rr) for rr in r]
    Bn = [norm(dipole_field_earth(p)) for p in P]
    δ = 10.0 # m, central differences for ∇|B|
    E3 = ([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0])
    G = map(P) do p
        B = dipole_field_earth(p)
        gradB = [(norm(dipole_field_earth(p .+ δ .* e)) - norm(dipole_field_earth(p .- δ .* e))) / (2δ) for e in E3]
        east = cross([0, 0, 1.0], p)
        ϱ = norm(east)
        dot(cross(B, gradB), east) / ϱ / (norm(B)^3 * ϱ)
    end
    ds = [norm(P[i+1] .- P[i]) for i in 1:length(P)-1]
    return DriftGeometry(fl, r, dr, Bn ./ Bn[1], ds, G)
end


"""
    DriftAngle(geo, E0, pitch0; q = -c.qe, m = c.me)

Eastward rotation angle φ(r) of the primary's gyrocenter about the dipole axis, collision-free
descent from gc0 with energy `E0` [eV] and pitch angle `pitch0` [rad] at gc0:
    dφ/ds = v_d,east / (ϱ v∥),   v_d = m (v∥² + v⊥²/2) / (q B³) B × ∇B,   v⊥² = v² sin²α0 B/B0
With w = (v∥/v)² = 1 - sin²α0 B/B0:  dφ/ds = (m v / q) G (1 + w) / (2√w).
Each cell is integrated exactly for w linear in s (G: cell mean), so the 1/√w singularity at
the mirror point is handled. Below the mirror radius φ keeps its mirror-point value.
"""
struct DriftAngle
    geo::DriftGeometry
    φ::Vector{Float64}       # at geo.r
    r_mirror::Float64        # -Inf if the electron does not mirror above geo.r[end]
end

function DriftAngle(geo::DriftGeometry, E0, pitch0; q = -c.qe, m = c.me)
    v = v_abs(Float64(E0))
    s2 = sin(pitch0)^2
    n = length(geo.r)
    φ = zeros(n)
    r_mirror = -Inf
    w0 = 1 - s2 * geo.bratio[1]
    for i in 1:n-1
        w1 = 1 - s2 * geo.bratio[i+1]
        ds = geo.ds[i]
        if w1 <= 0               # mirror point inside this cell
            f = w0 / (w0 - w1)
            ds *= f
            r_mirror = geo.r[i] - f * geo.dr
            w1 = 0.0
        end
        Gm = (geo.G[i] + geo.G[i+1]) / 2
        φ[i+1] = φ[i] + (m * v / q) * Gm * ds / (sqrt(w0) + sqrt(w1)) * (1 + (w0 + sqrt(w0 * w1) + w1) / 3)
        if r_mirror > -Inf
            φ[i+2:end] .= φ[i+1]
            break
        end
        w0 = w1
    end
    return DriftAngle(geo, φ, r_mirror)
end

# φ at radius rr (linear interpolation; 0 above the start radius, mirror value below the mirror point)
function (da::DriftAngle)(rr)
    r = da.geo.r
    rr >= r[1] && return 0.0
    rr <= r[end] && return da.φ[end]
    x = (r[1] - rr) / da.geo.dr
    i = floor(Int, x) + 1
    i >= length(r) && return da.φ[end]
    f = x - (i - 1)
    return (1 - f) * da.φ[i] + f * da.φ[i+1]
end


"""
    gyrocenter_line_distance(p, fl)        -> (d, d_east, d_pol)   without drift
    gyrocenter_line_distance(p, fl, da)    -> (d, d_east, d_pol)   with drift (da::DriftAngle)

Distance of position `p` from the gyrocenter line of the primary, perpendicular to B, with its
east and poleward components.
"""
gyrocenter_line_distance(p, fl::DipoleFieldLine) = offset_from_fieldline(p, fl)
gyrocenter_line_distance(p, fl::DipoleFieldLine, da::DriftAngle) = offset_from_fieldline(rotate_z(p, -da(norm(p))), fl)


"""
    gyrocenter_line_distances(df, pos, gc0; drift::Bool, dr = 100.0) -> (d, d_east, d_pol)

For every row of a result DataFrame (`load_result`): distance of `pos[i]` from the gyrocenter line
of its primary. Rows are in file order: a primary (generation 1) followed by its secondaries.
Energy and pitch of the primary are taken from its v0 (pitch relative to B at gc0).
"""
function gyrocenter_line_distances(df, pos, gc0; drift::Bool, dr = 100.0)
    fl = DipoleFieldLine(gc0)
    geo = drift ? DriftGeometry(fl; dr = dr) : nothing
    b0 = dipole_field_earth(fl.gc0)
    b0 ./= norm(b0)
    n = nrow(df)
    d, d_east, d_pol = zeros(n), zeros(n), zeros(n)
    da = nothing
    df.generation[1] == 1 || error("first row is not a primary electron")
    for i in 1:n
        if drift && df.generation[i] == 1
            v0 = df.v0[i]
            pitch0 = acos(clamp(dot(v0, b0) / norm(v0), -1, 1))
            da = DriftAngle(geo, E_ev(norm(v0)), pitch0)
        end
        d[i], d_east[i], d_pol[i] = drift ? gyrocenter_line_distance(pos[i], fl, da) : gyrocenter_line_distance(pos[i], fl)
    end
    return d, d_east, d_pol
end
