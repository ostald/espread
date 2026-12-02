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

# MSIS densities, only needed for the short trace inside initialize_primary_electron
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
