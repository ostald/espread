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