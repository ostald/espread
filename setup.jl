# Setup file for individual runs.

using Dates

#magnetic field model
#b_model = "vertical"
b_model = "dipole"

# Define initial energy
#E0 = 1e4 #eV
#e_energy = [100e3]
e_energy = [0.5e3, 1e3, 2e3, 4e3, 8e3, 16e3, 32e3]
e_energy = [1e3, 4e3, 16e3]

# Define number of particles in one batch
N_electrons = 1e2
nbatches = 1000

# starting altitude
alt0 = 600e3 #m

# Define pitch angle limits
pitch_limits_deg = [20, 90]
pitch_angle_distribution = "isotropic_below"
#lim_pitch_deg = 20 #deg
#lim_pitch = lim_pitch_deg/180*pi
#Bin! = dipole_field_earth!
#Bin! = convergent_vertical_field!
#pitch_limits_deg = 65:1:75
#pitch_limits_deg = [60]
#pitch_angle_distribution = "single_angle"
#pitch_limits_deg = 60:1:70
#pitch_angle_distribution = "single_angle"


nPerGyro = 20

# initiate seed
#Random.seed!(Int(E0)) # use energy as seed so that runs of the same energy are reproducible


#geomagnetic location of tromso:
# source https://eiscat.se/scientist/document/location-of-the-eiscat-facilities/
loc_gmag_deg = [66.73, 102.18]   # degrees lat, long, geomagnetic coord.
loc_gmag = loc_gmag_deg ./ 180 * pi

loc_geod_deg = [69.58, 19.23]
loc_geod = loc_geod_deg ./ 180 * pi

name = "r24_dipole_"
res_dir = joinpath("results", name * string(now()))
# to resume an interrupted run, set res_dir to its folder: batches with a finished .bin file are skipped
#res_dir = "results/r22_dipole_2026-..."

nprocesses = 100
# workers load espread.jl in groups of this size, each group waits for the previous one
# (loading 200 workers at once timed out in Sept 2025)
# how often a failed job is retried before it is given up
n_retries = 2

"""
TO DO

- Double ion not handled correctly yet
- some tracing?
"""