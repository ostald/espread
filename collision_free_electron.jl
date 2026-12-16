# Collision-free electron: its gyrocenter should follow the magnetic field line.
# Runs one traced Boris-mover trajectory without neutral collisions and without
# e-e energy loss, and saves the trace for the field-line analysis.
# (The e-e energy-loss comparison lives in ee_loss_comparison.jl.)

include("util.jl")
include("ode_boris_mover.jl")
include("setup.jl")

b_model = "dipole"
lim_pitch_deg = 20
pitch_angle_distribution = "single_angle"
E0 = 2500.0 #eV
name = "r21_collision_free_"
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

# make sure all values are floats
E0 = Float64(E0)
alt0 = Float64(alt0)
lim_pitch_deg = Float64(lim_pitch_deg)
loc_gmag = Float64.(loc_gmag)
loc_geod = Float64.(loc_geod)

seed_value = rand(Int)
Random.seed!(seed_value)
println("seed_value = ", seed_value)

# MSIS densities, only passed to keep the call signature of initialize_primary_electron (no longer
# used there, since it no longer runs a short trace)
hmin = 80e3       #m
hmax = alt0 + 1e4 #m
hintervals = 1e2  #m
densityf = make_densityf(hmin, hmax, hintervals, loc_geod)

lim_pitch = lim_pitch_deg/180*pi
null_f(x) = 0.0  # ne = Te = 0 disables e-e energy loss

r0, v0 = initialize_primary_electron(E0, loc_gmag, alt0, lim_pitch, c, b_model, nPerGyro, Bin!, densityf, null_f, null_f, pitch_angle_distribution)

# no neutral collisions: lam = 0, so the mover runs until the electron hits the ground or escapes
densityf = x -> 0

st, r, v, t = ode_boris_mover_mfp(Inf, r0, v0, -c.qe, c.me, Bin!, cs_all_sum, densityf, null_f, null_f, trace = true, nPerGyro = nPerGyro)

alt = altitude.(collect.(eachcol(r)))
E = E_ev.(norm.(eachcol(v)))
println("--- collision-free, no e-e loss ---")
println("  status            = ", st)
println("  steps             = ", length(t))
println("  duration [s]      = ", t[end])
println("  min altitude [km] = ", minimum(alt)/1e3)
println("  E start [eV]      = ", E[1])
println("  rel. dE           = ", (E[end] - E[1])/E[1])

res_file = joinpath(res_dir, "trace_$(E0)eV_$(lim_pitch_deg)deg.bin")
open(res_file, "w") do io
    serialize(io, (; E0, lim_pitch_deg, seed_value, nPerGyro, b_model, st, r, v, t))
end
println("trace saved: ", res_file)

## start of the trace: first 2 gyrations, in field-aligned coordinates around the nominal gyrocenter
#just visualizing the start of the trace, first 2 gyrations
using CairoMakie

# nominal gyrocenter, as in initialize_primary_electron (espread.jl)
if b_model == "dipole"
    lat_gmag = loc_gmag[1]
    gc0 = (c.re + alt0) .* [0, cos(lat_gmag), sin(lat_gmag)]
    B0 = dipole_field_earth(gc0)
elseif b_model == "vertical"
    gc0 = (c.re + alt0) .* [0, 0, 1]
    B0 = convergent_vertical_field(gc0)
end
u1, u2, u3 = local_orthogonal_basis(B0)   # right-handed, u3 along B

n_gyr = 2
idx = 1:min(n_gyr*nPerGyro + 1, size(r, 2))
fa = hcat([[dot(p, u1), dot(p, u2), dot(p, u3)] for p in eachcol(r[:, idx] .- gc0)]...)  # [m]
v_fa = [dot(v0, u1), dot(v0, u2), dot(v0, u3)]
v0_perp = norm(v_fa[1:2])
r_gyro = c.me * v0_perp / (c.qe * norm(B0))
println("gyroradius at start [m] = ", r_gyro)

fig = Figure(size = (1100, 520))
# view from above (looking down along B): x = u2, y = u1, so x × y = -u3 points at the viewer
ax1 = Axis(fig[1, 1], xlabel = "u2 [m]", ylabel = "u1 [m]", aspect = DataAspect(),
    title = "plane ⟂ B, view from above (B into page), first $(n_gyr) gyrations")
ϕ = range(0, 2pi, 200)
lines!(ax1, r_gyro .* cos.(ϕ), r_gyro .* sin.(ϕ), color = :gray, linestyle = :dash, label = "gyroradius circle")
scatterlines!(ax1, fa[2, :], fa[1, :], color = fa[3, :], markersize = 5, label = "trace")
scatter!(ax1, [0], [0], marker = :cross, markersize = 15, color = :black, label = "gyrocenter gc0")
scatter!(ax1, [fa[2, 1]], [fa[1, 1]], color = :red, markersize = 12, label = "start r0")
# v0_perp direction at the start (arrow length = 0.5 r_gyro)
arrows2d!(ax1, [fa[2, 1]], [fa[1, 1]], [v_fa[2]], [v_fa[1]], lengthscale = 0.5*r_gyro/v0_perp, color = :red)
Legend(fig[2, 1], ax1, orientation = :horizontal, framevisible = false)

# distance from the surface along the field line through gc0 [km]
if b_model == "dipole"
    s_fl = [dipole_fieldline_distance_to_surface(norm(p), gc0, c.re) for p in eachcol(r[:, idx])] ./ 1e3
else # convergent vertical field: the line is ~vertical near the axis, use altitude
    s_fl = altitude.(collect.(eachcol(r[:, idx]))) ./ 1e3
end
# up = away from the surface = -u3, so x = u2, y = u1 keeps the axes right-handed (u2 × u1 = -u3),
# i.e. the 3D view is not mirrored
ax2 = Axis3(fig[1, 2], xlabel = "u2 [m]", ylabel = "u1 [m]", zlabel = "distance from surface along B [km]",
    zlabeloffset = 70, title = "$(E0) eV, $(lim_pitch_deg)° pitch, $(b_model)")
lines!(ax2, fa[2, :], fa[1, :], s_fl, color = fa[3, :])
lines!(ax2, [0, 0], [0, 0], [minimum(s_fl), maximum(s_fl)], color = :black, linestyle = :dash)
scatter!(ax2, [fa[2, 1]], [fa[1, 1]], [s_fl[1]], color = :red, markersize = 12)
println("start: altitude [km] = ", altitude(r[:, 1])/1e3, ", distance along field line [km] = ", s_fl[1])

fig_file = joinpath(res_dir, "trace_start.png")
save(fig_file, fig)
println("figure saved: ", fig_file)
fig

## gyrocenter of the first 2 gyrations vs the field line through gc0
# focusing on gyrocenter
#
#
# Trace layout (ode_boris_mover_mfp): column j holds r_j, the half-step velocity v_{j-1/2} that
# moved the electron to r_j (column 1: r0 and v0, which the mover treats as v_{-1/2}), and t_j.
# The step from r_j uses B(r_j) and Dt_j = t_{j+1} - t_j. Gyrocenter at r_j, exact for the Boris
# scheme in a uniform field:
#   v_j  = (v_{j-1/2} + v_{j+1/2})/2          (tangent to the discrete orbit at r_j)
#   gc_j = r_j - Dt (1 + |h|²)/(2|h|²) h × v_j,  |h| = tan(ω_c Dt/2), along q B
# computed by boris_gyrocenter (ode_boris_mover.jl), which uses the same h as the mover. With the
# continuous gyroradius instead, gc would wobble by ~cm, hiding the µm-scale drift.
Bfield = b_model == "dipole" ? dipole_field_earth : convergent_vertical_field
q = -c.qe
jgc = 1:min(last(idx), size(r, 2) - 1)
gc = zeros(3, length(jgc))
for (k, j) in enumerate(jgc)
    gc[:, k] = boris_gyrocenter(r[:, j], v[:, j], Bin!, q, c.me, nPerGyro)
    # old, for the mover without phase correction (h = q Dt B/(2m)):
    #Bj = Bfield(r[:, j])
    #h2 = (q*(t[j+1] - t[j])/(2*c.me))^2 * dot(Bj, Bj)
    #vj = (v[:, j] .+ v[:, j+1]) ./ 2
    #gc[:, k] = r[:, j] .- (1 + h2) * c.me/(q*dot(Bj, Bj)) .* cross(Bj, vj)
end

# point on the field line through gc0 at the same radius (dipole: r = L cos²λ in the meridian
# plane of gc0, x = 0), or on the axis at the same height (convergent vertical field)
if b_model == "dipole"
    sλ0 = gc0[3]/norm(gc0)
    L_fl = norm(gc0)/(1 - sλ0^2)
    fl_point = p -> (rr = norm(p); sλ = sign(sλ0)*sqrt(1 - rr/L_fl); rr .* [0, sqrt(1 - sλ^2), sλ])
else
    fl_point = p -> [0, 0, p[3]]
end

# offset gc - field line in the local basis at the field-line point. The line is straight on
# these (µm) scales, so the u1, u2 components are the distance ⟂ B; the u3 component is only an
# artifact of matching by radius.
d = zeros(3, length(jgc))
for k in axes(gc, 2)
    pfl = fl_point(gc[:, k])
    w1, w2, w3 = local_orthogonal_basis(Bfield(pfl))
    dk = gc[:, k] .- pfl
    d[:, k] = [dot(dk, w1), dot(dk, w2), dot(dk, w3)]
end

# expected gradient-curvature drift at gc0 (curl-free field): v_d = m (v∥² + v⊥²/2)/(q B³) B × ∇B
B0n = norm(B0)
δ = 10.0 # m, central differences for ∇|B|
gradB = [(norm(Bfield(gc0 .+ δ .* e)) - norm(Bfield(gc0 .- δ .* e)))/(2δ) for e in ([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0])]
v_par0 = dot(v0, B0)/B0n
v_drift = c.me*(v_par0^2 + v0_perp^2/2)/(q*B0n^3) .* cross(B0, gradB)
vd_fa = [dot(v_drift, u1), dot(v_drift, u2), dot(v_drift, u3)]
T_gyro = 2pi*c.me/(c.qe*B0n)
tg = t[jgc] .- t[1]
d_exp = d[1:2, 1] .+ vd_fa[1:2] .* tg'   # expected track, from the first gyrocenter estimate

# least-squares drift velocity of the computed gyrocenters
A = hcat(ones(length(tg)), tg)
fit1, fit2 = A \ d[1, :], A \ d[2, :]
println("--- gyrocenter vs field line (first $(n_gyr) gyrations) ---")
println("  initial offset ⟂ B [µm]  (u1, u2) = ", d[1:2, 1] .* 1e6)
println("  max |offset ⟂ B| [µm]             = ", maximum(hypot.(d[1, :], d[2, :]))*1e6)
println("  fitted drift [m/s]   (u1, u2)     = ", (fit1[2], fit2[2]))
println("  rms residual of the fit [µm]  (u1, u2) = ", (sqrt(sum(abs2, d[1, :] .- A*fit1)/length(tg)), sqrt(sum(abs2, d[2, :] .- A*fit2)/length(tg))) .* 1e6)
println("  expected ∇B+curv drift [m/s] (u1, u2, u3) = ", vd_fa)
println("  |u3 matching artifact| max [µm]   = ", maximum(abs.(d[3, :]))*1e6)

# name the u2 direction for the dipole: east = ẑ × r̂ at gc0
u2_name = "u2"
if b_model == "dipole"
    east = cross([0, 0, 1.0], gc0); east ./= norm(east)
    u2_name = dot(u2, east) > 0 ? "u2 (east)" : "u2 (west)"
end

# The constant initial offset (~cm, from the start setup) is much larger than the drift over
# 2 gyrations (~µm), so plot the displacement relative to the first gyrocenter estimate and give
# the offset in the title.
dd = (d[1:2, :] .- d[1:2, 1]) .* 1e6      # µm
dd_exp = (d_exp .- d[1:2, 1]) .* 1e6      # µm
offset_str = "initial offset from field line: u1 = $(round(d[1, 1]*1e3, digits = 2)) mm, $(u2_name) = $(round(d[2, 1]*1e3, digits = 2)) mm"

fig2 = Figure(size = (1100, 560))
Label(fig2[0, 1:3], "gyrocenter vs field line through gc0, $(E0) eV, $(lim_pitch_deg)° pitch, $(b_model)\n" * offset_str,
    fontsize = 16)
# same view as trace_start.png: from above, x = u2, y = u1
ax3 = Axis(fig2[1, 1], xlabel = "$(u2_name) displacement [µm]", ylabel = "u1 displacement [µm]",
    title = "displacement ⟂ B since start, view from above (axes not to scale)")
scatterlines!(ax3, dd[2, :], dd[1, :], color = tg ./ T_gyro, markersize = 6, label = "gyrocenter (Boris)")
lines!(ax3, dd_exp[2, :], dd_exp[1, :], color = :black, linestyle = :dash, label = "expected ∇B + curvature drift")
Colorbar(fig2[1, 2], colormap = :viridis, limits = extrema(tg ./ T_gyro), label = "time [gyroperiods]")
Legend(fig2[2, 1], ax3, orientation = :horizontal, framevisible = false)

ax4 = Axis(fig2[1, 3], xlabel = "time [gyroperiods]", ylabel = "displacement ⟂ B [µm]",
    title = "components")
lines!(ax4, tg ./ T_gyro, dd[1, :], color = :royalblue, label = "u1")
lines!(ax4, tg ./ T_gyro, dd[2, :], color = :darkorange, label = u2_name)
lines!(ax4, tg ./ T_gyro, dd_exp[1, :], color = :royalblue, linestyle = :dash)
lines!(ax4, tg ./ T_gyro, dd_exp[2, :], color = :darkorange, linestyle = :dash, label = "expected drift")
axislegend(ax4, position = :lb, framevisible = false)

fig2_file = joinpath(res_dir, "gyrocenter_vs_fieldline.png")
save(fig2_file, fig2)
println("figure saved: ", fig2_file)
fig2

## drift of the gyrocenter all the way down to the surface
# Gyrocenter at every step of the trace, averaged over each full gyration (nPerGyro steps) to
# remove the µm wobble at the gyrofrequency.
# In the dipole the drift is purely azimuthal, so the field line the electron follows turns around
# the dipole axis by φ, and the displacement is ϱ*φ with ϱ the distance from the axis. ϱ shrinks on
# the way down (converging field lines), so the displacement is not just the integral of v_d:
#   dφ/dt = v_d/ϱ,   v_d = m (v∥² + v⊥²/2)/(q B³) B × ∇B
# Theory uses only the start values: energy and magnetic moment conserved, v⊥² = v⊥0² B/B0.
# Known step-size effect: the phase correction of the mover slows the drift slightly (~0.6% at
# nPerGyro = 20). The offset in the meridian plane was ~1 mm at the surface before the velocity
# update of the mover was time-centred (Dt_rot), now ~10 µm.
function gyrocenters_averaged(r, v, t, Bin!, q, m, nPerGyro)
    n_g = (size(r, 2) - 1) ÷ nPerGyro   # number of full gyrations
    gcs = zeros(3, n_g)
    tgs = zeros(n_g)
    for i in 1:n_g, j in (i-1)*nPerGyro .+ (1:nPerGyro)
        gcs[:, i] .+= boris_gyrocenter(r[:, j], v[:, j], Bin!, q, m, nPerGyro) ./ nPerGyro
        tgs[i] += t[j]/nPerGyro
    end
    return gcs, tgs
end

# eastward ∇B + curvature drift [m/s] at p, and distance ϱ from the dipole axis [m]
function expected_east_drift(p, v2, v2_perp0, B0n, Bfield, east, q, m)
    B = Bfield(p); Bn = norm(B)
    δ = 10.0 # m
    gradB = [(norm(Bfield(p .+ δ .* e)) - norm(Bfield(p .- δ .* e)))/(2δ) for e in ([1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0])]
    v2_perp = v2_perp0*Bn/B0n
    v2_par = v2 - v2_perp
    return m*(v2_par + v2_perp/2)/(q*Bn^3) * dot(cross(B, gradB), east), hypot(p[1], p[2])
end

if b_model == "dipole"
    gcs, tgs = gyrocenters_averaged(r, v, t, Bin!, q, c.me, nPerGyro)
    n_g = length(tgs)
    alt_gc = altitude.(collect.(eachcol(gcs))) ./ 1e3   # km

    # measured: east displacement, and offset from the field line through gc0 in the meridian plane
    d_east = [dot(p, east) for p in eachcol(gcs)]       # m (gc0 has no east component)
    d_u1 = zeros(n_g)
    for k in 1:n_g
        pfl = fl_point(gcs[:, k])
        # distance from the axis, so that the eastward turn does not count as an offset
        p_mer = [0, hypot(gcs[1, k], gcs[2, k]), gcs[3, k]]
        d_u1[k] = dot(p_mer .- pfl, local_orthogonal_basis(Bfield(pfl))[1])
    end

    # expected, evaluated along the field line through gc0
    vϱ = [expected_east_drift(fl_point(gcs[:, k]), dot(v0, v0), v0_perp^2, B0n, Bfield, east, q, c.me) for k in 1:n_g]
    vd_exp, ϱ = first.(vϱ), last.(vϱ)
    φdot = vd_exp ./ ϱ
    φ_exp = φdot[1]*(tgs[1] - t[1]) .+ [0; cumsum(diff(tgs) .* (φdot[1:end-1] .+ φdot[2:end]) ./ 2)]
    d_exp_east = ϱ .* φ_exp

    # measured drift velocity ϱ dφ/dt, over blocks of n_b gyrations
    n_b = 200
    φ_m = d_east ./ ϱ
    kb = 1:n_b:n_g-n_b
    vd_m = [(φ_m[k+n_b] - φ_m[k])/(tgs[k+n_b] - tgs[k])*ϱ[k+n_b÷2] for k in kb]
    alt_b = alt_gc[kb .+ n_b÷2]
    ratio = vd_m ./ vd_exp[kb .+ n_b÷2]

    r_gyro_end = r_gyro*sqrt(B0n/norm(Bfield(gcs[:, end])))
    println("--- drift down to the surface ($(n_g) gyrations, $(round(t[end]*1e3, digits = 2)) ms) ---")
    println("  last gyrocenter altitude [km]       = ", alt_gc[end])
    println("  east displacement at surface [cm]   = ", d_east[end]*1e2, "  (expected ", d_exp_east[end]*1e2, ")")
    println("  drift velocity start, surface [m/s] = ", (vd_m[1], vd_m[end]), "  (expected ", (vd_exp[1], vd_exp[end]), ")")
    println("  drift measured/expected, min, max   = ", extrema(ratio))
    println("  max |offset in meridian plane| [µm] = ", maximum(abs.(d_u1))*1e6)
    println("  gyroradius start, surface [m]       = ", (r_gyro, r_gyro_end))

    c_m, c_e = colorant"#2a78d6", :black
    fig3 = Figure(size = (1300, 560))
    Label(fig3[0, 1:3], "gyrocenter drift from $(round(Int, alt0/1e3)) km to the surface, $(E0) eV, $(lim_pitch_deg)° pitch, $(b_model), no collisions\n" *
        "east displacement at the surface: $(round(d_east[end]*1e2, digits = 2)) cm (theory $(round(d_exp_east[end]*1e2, digits = 2)) cm), gyroradius there: $(round(r_gyro_end, digits = 2)) m",
        fontsize = 16)
    ax5 = Axis(fig3[1, 1], xlabel = "east displacement [cm]", ylabel = "altitude [km]", title = "displacement from the start field line")
    l_m = lines!(ax5, d_east .* 1e2, alt_gc, color = c_m, linewidth = 3)
    l_e = lines!(ax5, d_exp_east .* 1e2, alt_gc, color = c_e, linestyle = :dash, linewidth = 1.5)
    ax6 = Axis(fig3[1, 2], xlabel = "eastward drift velocity [m/s]", title = "drift velocity")
    lines!(ax6, vd_m, alt_b, color = c_m, linewidth = 3)
    lines!(ax6, vd_exp, alt_gc, color = c_e, linestyle = :dash, linewidth = 1.5)
    ax7 = Axis(fig3[1, 3], xlabel = "offset in the meridian plane (u1) [µm]", title = "north-south offset from the field line")
    vlines!(ax7, [0], color = c_e, linestyle = :dash, linewidth = 1.5)
    lines!(ax7, d_u1 .* 1e6, alt_gc, color = c_m, linewidth = 2)
    linkyaxes!(ax5, ax6, ax7)
    Legend(fig3[2, 1:3], [l_m, l_e], ["gyrocenter of the traced electron (gyration average)", "expected ∇B + curvature drift"],
        orientation = :horizontal, framevisible = false)

    fig3_file = joinpath(res_dir, "drift_to_surface.png")
    save(fig3_file, fig3)
    println("figure saved: ", fig3_file)
    fig3
end
