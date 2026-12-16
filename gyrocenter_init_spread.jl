# Start gyrocenters of many electrons from initialize_primary_electron, compared with the
# field line through the nominal gyrocenter gc0. No propagation: the gyrocenter is computed from
# r0, v0 with a single Boris velocity rotation at r0 (position is not stepped).
#
# Three start positions per electron:
#   nominal        : r0 as set up from gc0, phase and the half-step shift, before any correction
#   old correction : nominal r0 shifted by the mean of the first nPerGyro trace positions (what
#                    initialize_primary_electron did before; rebuilt here for comparison)
#   Boris-exact    : r0 as returned by initialize_primary_electron (boris_exact_r0)
# The corrections only shift r0 and leave v0 unchanged, so the start phase is recovered from v0
# and the nominal r0 is rebuilt from it.

include("util.jl")
include("ode_boris_mover.jl")
include("setup.jl")

b_model = "dipole"
lim_pitch_deg = 20
pitch_angle_distribution = "single_angle"
E0 = 2500.0 #eV
N = 100
name = "r21_gc_init_spread_"
res_dir = joinpath("results", name * string(now()))
mkdir(res_dir)
save_commit_hash(res_dir)

include("espread.jl")

Bin!(B, p) = 0
if b_model == "dipole"
    Bin!(B, p) = dipole_field_earth!(B, p)
elseif b_model == "vertical"
    Bin!(B, p) = convergent_vertical_field!(B, p)
end
Bfield = b_model == "dipole" ? dipole_field_earth : convergent_vertical_field

E0 = Float64(E0)
alt0 = Float64(alt0)
lim_pitch_deg = Float64(lim_pitch_deg)
loc_gmag = Float64.(loc_gmag)
loc_geod = Float64.(loc_geod)

seed_value = rand(Int)
Random.seed!(seed_value)
println("seed_value = ", seed_value)

# MSIS densities, only passed to keep the call signature of initialize_primary_electron
hmin = 80e3       #m
hmax = alt0 + 1e4 #m
hintervals = 1e2  #m
densityf = make_densityf(hmin, hmax, hintervals, loc_geod)
lim_pitch = lim_pitch_deg/180*pi
null_f(x) = 0.0

# boris_gyrocenter and boris_exact_r0 are now in ode_boris_mover.jl. Old local version
# (mover without phase correction):
#"""
#    boris_gyrocenter(r, v_minus, Bfield, q, m, nPerGyro)
#
#Gyrocenter at position `r` for the half-step velocity `v_minus` = v_{-1/2}, exact for the Boris
#scheme in a uniform field. One Boris velocity rotation at `r` (same Dt as ode_boris_mover_mfp)
#gives v_{+1/2}; then v = (v_{-1/2} + v_{+1/2})/2 and gc = r - (1 + |h|²) m/(q B²) B × v,
#h = q Dt B/(2m), |h| = tan(θ/2) with θ the Boris rotation angle per step.
#"""
#function boris_gyrocenter(r, v_minus, Bfield, q, m, nPerGyro)
#    B = Bfield(r)
#    Dt = (1/nPerGyro) / (abs(q)*norm(B)/m/(2pi))
#    h = (q*Dt/(2m)) .* B
#    s = 2 .* h ./ (1 + dot(h, h))
#    v_plus = v_minus .+ cross(v_minus .+ cross(v_minus, h), s)
#    vj = (v_minus .+ v_plus) ./ 2
#    return r .- (1 + dot(h, h)) * m/(q*dot(B, B)) .* cross(B, vj)
#end

# nominal gyrocenter and field line through it (as in initialize_primary_electron)
if b_model == "dipole"
    gc0 = (c.re + alt0) .* [0, cos(loc_gmag[1]), sin(loc_gmag[1])]
    sλ0 = gc0[3]/norm(gc0)
    L_fl = norm(gc0)/(1 - sλ0^2)
    fl_point = p -> (rr = norm(p); sλ = sign(sλ0)*sqrt(1 - rr/L_fl); rr .* [0, sqrt(1 - sλ^2), sλ])
else
    gc0 = (c.re + alt0) .* [0, 0, 1]
    fl_point = p -> [0, 0, p[3]]
end
B0 = Bfield(gc0)
u1, u2, u3 = local_orthogonal_basis(B0)

# offset of a gyrocenter from the field line, ⟂ B, in the local basis at the field-line point
function fl_offset(gc)
    pfl = fl_point(gc)
    w1, w2, _ = local_orthogonal_basis(Bfield(pfl))
    dk = gc .- pfl
    return [dot(dk, w1), dot(dk, w2)]
end

# now in ode_boris_mover.jl, old local version:
#"""
#    boris_exact_r0(gc0, v0, Bfield, q, m, nPerGyro; n_iter = 3)
#
#Suggested fix: start position r0 whose Boris gyrocenter (see `boris_gyrocenter`) is exactly
#`gc0`, for the half-step start velocity `v0`. Inverts gc = r0 - ρ(r0), with
#ρ(r0) = (1 + |h|²) m/(q B²) B × v̄ and B = B(r0), by fixed-point iteration r0 = gc0 + ρ(r0)
#(ρ depends on r0 only through B, so this converges to machine precision in 2-3 iterations).
#Uses the Boris orbit radius (√(1+|h|²) larger than m v⊥/(qB)) and the half-step phase shift
#automatically, so no trace-based correction is needed.
#"""
#function boris_exact_r0(gc0, v0, Bfield, q, m, nPerGyro; n_iter = 3)
#    r0 = copy(gc0)
#    for _ in 1:n_iter
#        r0 = gc0 .+ (r0 .- boris_gyrocenter(r0, v0, Bfield, q, m, nPerGyro))
#    end
#    return r0
#end

"""
    boris_positions(r0, v0, Bfield, q, m, nPerGyro, n_steps)

Positions r_0 … r_n of `n_steps` Boris steps, the same scheme and time step as
ode_boris_mover_mfp without collisions or energy loss (used here only to stop after a few
gyrations instead of running to the ground). Also returns the times.
"""
function boris_positions(r0, v0, Bfield, q, m, nPerGyro, n_steps)
    r, v = copy(r0), copy(v0)
    rs = zeros(3, n_steps + 1); rs[:, 1] = r
    ts = zeros(n_steps + 1)
    for k in 1:n_steps
        B = Bfield(r)
        Dt, h = boris_dt_h(B, q, m, nPerGyro)
        #Dt = (1/nPerGyro) / (abs(q)*norm(B)/m/(2pi))
        #h = (q*Dt/(2m)) .* B
        s = 2 .* h ./ (1 + dot(h, h))
        v = v .+ cross(v .+ cross(v, h), s)
        r = r .+ v .* Dt
        rs[:, k+1] = r
        ts[k+1] = ts[k] + Dt
    end
    return rs, ts
end

q = -c.qe
halfstep = pi/nPerGyro
methods = ["nominal (no correction)", "old correction (trace mean)", "Boris-exact (current code)"]
n_gyr = 3
n_steps = n_gyr*nPerGyro
phase = zeros(N)
d0 = zeros(3, 2, N)             # start gyrocenter − field line, per method [m]
dist = zeros(3, n_steps + 1, N) # electron distance ⟂ B from the field line through gc0 [m]
ts = zeros(n_steps + 1)
shift = zeros(N)                # |r0_exact - r0_nominal| [m]
for i in 1:N
    r0, v0 = initialize_primary_electron(E0, loc_gmag, alt0, lim_pitch, c, b_model, nPerGyro, Bin!, densityf, null_f, null_f, pitch_angle_distribution)
    # start phase from v0: v_perp = v0_perp*(-sin φ, cos φ) in (u1, u2)
    a1, a2 = dot(v0, u1), dot(v0, u2)
    φ = mod(atan(-a1, a2), 2pi)
    v_perp = hypot(a1, a2)
    r_gyro = c.me*v_perp/(c.qe*norm(B0))
    r0_nom = gc0 .+ r_gyro .* (cos(φ + halfstep) .* u1 .+ sin(φ + halfstep) .* u2)
    # old correction: shift by the mean of the first nPerGyro trace positions, ⟂ B
    rs_nom, _ = boris_positions(r0_nom, v0, Bfield, q, c.me, nPerGyro, nPerGyro - 1)
    dr = sum(rs_nom, dims = 2)[:] ./ nPerGyro
    r0_old = r0_nom .+ gc0 .- (dr .- dot(dr .- gc0, u3) .* u3)
    #r0_ex = boris_exact_r0(gc0, v0, Bfield, q, c.me, nPerGyro)
    phase[i] = φ
    shift[i] = norm(r0 .- r0_nom)
    for (m_i, r0_m) in enumerate((r0_nom, r0_old, r0))
        d0[m_i, :, i] = fl_offset(boris_gyrocenter(r0_m, v0, Bin!, q, c.me, nPerGyro))
        rs, ts_i = boris_positions(r0_m, v0, Bfield, q, c.me, nPerGyro, n_steps)
        dist[m_i, :, i] = [norm(fl_offset(p)) for p in eachcol(rs)]
        global ts = ts_i
    end
end

# Boris orbit radius at gc0 for this pitch: the distance an exactly centred electron keeps
# (R_B = v⊥ Dt/(2 sin(θ/2)) with θ = ω_c Dt = 2π/nPerGyro)
#h0 = (q*(1/nPerGyro)/(c.qe*norm(B0)/c.me/(2pi))/(2*c.me))*norm(B0)
v0_perp = v_abs(E0)*sin(lim_pitch)
r_L = c.me*v0_perp/(c.qe*norm(B0))
R_B = r_L * halfstep/sin(halfstep)
#R_B = c.me*v0_perp/(c.qe*norm(B0)) * sqrt(1 + h0^2)
T_gyro = 2pi*c.me/(c.qe*norm(B0))

mag(d) = hypot.(d[1, :], d[2, :])
println("--- start gyrocenter vs field line through gc0, $(N) electrons ---")
for m_i in 1:3
    o = mag(d0[m_i, :, :])
    println("  ", rpad(methods[m_i], 28), " |offset| [mm]: mean = ", sum(o)/N*1e3, ", min = ", minimum(o)*1e3, ", max = ", maximum(o)*1e3)
end
println("  correction shift |Δr0| [mm]: min = ", minimum(shift)*1e3, ", max = ", maximum(shift)*1e3)
println("  Boris orbit radius R_B [m] = ", R_B, "  (continuous m v⊥/(qB) = ", r_L, ")")
for m_i in 1:3
    println("  ", rpad(methods[m_i], 28), " electron distance − R_B over $(n_gyr) gyrations [mm]: ",
        extrema(dist[m_i, :, :] .- R_B) .* 1e3)
end

open(joinpath(res_dir, "gc_init_spread.bin"), "w") do io
    serialize(io, (; E0, lim_pitch_deg, seed_value, nPerGyro, b_model, N, methods, phase, d0, dist, ts, R_B, shift))
end

using CairoMakie
east = cross([0, 0, 1.0], gc0)
u2_name = (b_model == "dipole" && dot(u2, east) < 0) ? "u2 (west)" : (b_model == "dipole" ? "u2 (east)" : "u2")

fig = Figure(size = (1100, 520))
Label(fig[0, 1:2], "start gyrocenter − field line through gc0, $(N) electrons, $(E0) eV, $(lim_pitch_deg)° pitch, $(b_model), nPerGyro = $(nPerGyro)",
    fontsize = 16)
# view from above, as in trace_start.png: x = u2, y = u1
ax1 = Axis(fig[1, 1], xlabel = "$(u2_name) offset [mm]", ylabel = "u1 offset [mm]", aspect = DataAspect(),
    title = "plane ⟂ B, view from above")
mcolors = [:gray, :darkorange, :royalblue]
scatter!(ax1, [0], [0], marker = :cross, markersize = 15, color = :black, label = "field line")
for m_i in 1:3
    scatter!(ax1, d0[m_i, 2, :] .* 1e3, d0[m_i, 1, :] .* 1e3, color = mcolors[m_i], markersize = 7, label = methods[m_i])
end
Legend(fig[2, 1:2], ax1, orientation = :horizontal, framevisible = false)

# log scale: the Boris-exact offsets are many orders of magnitude smaller
ax2 = Axis(fig[1, 2], xlabel = "start phase φ [rad]", ylabel = "|offset ⟂ B| [mm]", yscale = log10,
    title = "offset vs start phase")
for m_i in 1:3
    scatter!(ax2, phase, max.(mag(d0[m_i, :, :]), 1e-15) .* 1e3, color = mcolors[m_i], markersize = 7)
end

fig_file = joinpath(res_dir, "gc_init_spread.png")
save(fig_file, fig)
println("figure saved: ", fig_file)

## electron distance from the field line through gc0 over the first gyrations
# An electron centred on the field line keeps the Boris orbit radius R_B; an off-centre start makes
# the distance oscillate at the gyrofrequency with amplitude = gyrocenter offset.
fig2 = Figure(size = (1300, 480))
Label(fig2[0, 1:3], "electron distance ⟂ B from the field line through gc0 − R_B (R_B = $(round(R_B, digits = 4)) m), $(N) electrons, $(E0) eV, $(lim_pitch_deg)° pitch, $(b_model)",
    fontsize = 16)
axs = [Axis(fig2[1, m_i], xlabel = "time [gyroperiods]", ylabel = m_i == 1 ? "distance − R_B [mm]" : "",
    title = methods[m_i]) for m_i in 1:3]
linkyaxes!(axs...)
for m_i in 1:3, i in 1:N
    lines!(axs[m_i], ts ./ T_gyro, (dist[m_i, :, i] .- R_B) .* 1e3, color = phase[i], colormap = :twilight,
        colorrange = (0, 2pi), linewidth = 0.8)
end
Colorbar(fig2[1, 4], colormap = :twilight, limits = (0, 2pi), label = "start phase φ [rad]")

fig2_file = joinpath(res_dir, "distance_from_fieldline.png")
save(fig2_file, fig2)
println("figure saved: ", fig2_file)

# zoom on the Boris-exact start: the remaining variation (µm) from the non-uniform field
fig3 = Figure(size = (650, 450))
ax3 = Axis(fig3[1, 1], xlabel = "time [gyroperiods]", ylabel = "distance − R_B [µm]",
    title = "$(methods[3]): zoom")
for i in 1:N
    lines!(ax3, ts ./ T_gyro, (dist[3, :, i] .- R_B) .* 1e6, color = phase[i], colormap = :twilight,
        colorrange = (0, 2pi), linewidth = 0.8)
end
Colorbar(fig3[1, 2], colormap = :twilight, limits = (0, 2pi), label = "start phase φ [rad]")
fig3_file = joinpath(res_dir, "distance_from_fieldline_exact_zoom.png")
save(fig3_file, fig3)
println("figure saved: ", fig3_file)
fig
