using LinearAlgebra
using StatsBase
include("analysis_util.jl")
include("constants.jl")

dir = "results/r16_reevaluate-correctedMagField_2026-07-08T17:41:57.774/"
dir = "results/r17_reevaluate-correctedMagField_2026-08-15T20:00:37.960/"
dir = "results/r19_Yuri_pulsatingAurora_2026-08-25T16:10:33.477/"
dir = "results/r23_dipole_2026-12-17T16:46:49.346/"
dir_con = readdir(dir)
dir_con_raw = filter(x-> contains(x, ".bin"), dir_con)

# dipole: start gyrocenter of the primaries, for the distance to their gyrocenter line.
# loc_gmag and alt0 are not saved in the result files: taken from setup.jl, which must match the evaluated run
include("setup.jl")
include("gyrocenter_line.jl")
gc0 = start_gyrocenter(loc_gmag, alt0)

# old version (until 2026-12-25): one histogram file per batch, summed afterwards. The dense batch histograms
# are ~1 GB per batch file (hrp 276 MB, xyz ~700 MB), r23 would need ~8 TB per version: replaced by the
# in-memory sums below.
#=
if !isdir(joinpath(dir, "hist"))
    mkdir(joinpath(dir, "hist"))
end

#for file in dir_con_raw
Threads.@threads for file in dir_con_raw   # batch files are independent: start julia with -t N
    #file = dir_con_raw[2]
    println("Processing file: ", file)
    E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, df = load_result(joinpath(dir, file))
    n_electrons = size(filter(x -> x.generation == 1, df), 1)
    if !(n_electrons in [100, 1000])
        println("number of electrons in this batch: ", n_electrons)
    end
    #@assert n_electrons == 1000

    df.E0 = E_ev.(norm.(df.v0))
    df.E_end = E_ev.(norm.(df.v))
    sanity_checks(df)

    ## primary electrons:
    df.alt0 = altitude.(df.r0)
    df.alt_end = altitude.(df.r)
    df_alt0 = filter(:alt0 => x -> x > 599e3, df)

    #choose ending altitude for primary electrons, starting altitude for secondaries:
    df.alt = ifelse.(df.alt0 .> 599e3, df.alt_end, df.alt0)

    #choose ending position for primary electrons, starting position for secondaries:
    df.pos_earth_centered = ifelse.(df.alt0 .> 599e3, df.r, df.r0)
    #if contains(dir, "conic")
        p0 = [0, 0, c.re]
        df.pos = [p - p0 for p in df.pos_earth_centered]
    #elseif contains(dir, "dipole")
    #    error("not implemented yet")
    #else
    #    error("unknown field model")
    #end


    #if contains(dir, "dipole")
    #    error("not implemented yet. phase, rdist calculation need to take gyrocenter into account.")
    #end
    #df.phase = phase_angle.(df.pos)
    #df.rdist = [norm(p[1:2]) for p in df.pos]
    if contains(dir, "dipole")
        # distance from the gyrocenter line of the primary, perpendicular to B (gyrocenter_line.jl),
        # including the eastward drift of the primary's gyrocenter (collision-free, from its start energy and pitch).
        # pos: x = east, y = poleward component of that distance, z = altitude
        # (phase = atan(x, y) as for the vertical field)
        rd, x, y = gyrocenter_line_distances(df, df.pos_earth_centered, gc0; drift = true)
        df.rdist, df.phase = rd, atan.(x, y)
        df.pos = [[xi, yi, a] for (xi, yi, a) in zip(x, y, df.alt)]
        # same, without the drift: distance from the field line through the start gyrocenter
        rd, x, y = gyrocenter_line_distances(df, df.pos_earth_centered, gc0; drift = false)
        df.rdist_nodrift, df.phase_nodrift = rd, atan.(x, y)
        df.pos_nodrift = [[xi, yi, a] for (xi, yi, a) in zip(x, y, df.alt)]
    else
        df.phase = phase_angle.(df.pos)
        df.rdist = [norm(p[1:2]) for p in df.pos]
    end

    df.pitch = pitch_angle.(df.v0)   # vertical field only (angle to -z, not to B)


    #define histogram bins
    h_edges = collect(60e3:1e2:300e3)
    r_edges = collect(0:0.5:100)
    p_edges = collect(-pi:pi/36:pi)

    h_middle = h_edges[1:end-1] + diff(h_edges)/2
    r_middle = r_edges[1:end-1] + diff(r_edges)/2
    p_middle = p_edges[1:end-1] + diff(p_edges)/2

    his_hrp = fit(Histogram, (df.alt, df.rdist, df.phase), (h_edges, r_edges, p_edges))
    open(joinpath(dir, "hist", "h_hrp_$(file[5:end-4]).hist"), "w") do io
        serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_hrp])
    end


    x_edges = collect(-20.5:0.1:20.5)
    y_edges = copy(x_edges)
    z_edges = collect(80e3:1e3:600e3) 
    #intervalls of 1km bc of resolution of atmosphere? => can maybe be updated now. or maybe due to size of histogram?

    x_middle = x_edges[1:end-1] + diff(x_edges)/2
    y_middle = y_edges[1:end-1] + diff(y_edges)/2
    z_middle = z_edges[1:end-1] + diff(z_edges)/2

    his_xyz = fit(Histogram, ([p[1] for p in df.pos], [p[2] for p in df.pos], [p[3] for p in df.pos]), (x_edges, y_edges, z_edges))
    open(joinpath(dir, "hist", "h_xyz_$(file[5:end-4]).hist"), "w") do io
        serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_xyz])
    end

    # dipole: the same histograms without the drift of the primary's gyrocenter, in hist_nodrift (same file names)
    if contains(dir, "dipole")
        isdir(joinpath(dir, "hist_nodrift")) || mkdir(joinpath(dir, "hist_nodrift"))
        his_hrp = fit(Histogram, (df.alt, df.rdist_nodrift, df.phase_nodrift), (h_edges, r_edges, p_edges))
        open(joinpath(dir, "hist_nodrift", "h_hrp_$(file[5:end-4]).hist"), "w") do io
            serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_hrp])
        end
        his_xyz = fit(Histogram, ([p[1] for p in df.pos_nodrift], [p[2] for p in df.pos_nodrift], [p[3] for p in df.pos_nodrift]), (x_edges, y_edges, z_edges))
        open(joinpath(dir, "hist_nodrift", "h_xyz_$(file[5:end-4]).hist"), "w") do io
            serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_xyz])
        end
    end

end


# sum the batch histograms; dipole: also the ones without drift
hist_dirs = contains(dir, "dipole") ? [("hist", "hist_summed"), ("hist_nodrift", "hist_nodrift_summed")] : [("hist", "hist_summed")]
for (hdir, sdir) in hist_dirs
    #if !isdir(joinpath(dir, "hist_summed"))
    if !isdir(joinpath(dir, sdir))
        #mkdir(joinpath(dir, "hist_summed"))
        mkdir(joinpath(dir, sdir))
    end
    #dir_con = readdir(joinpath(dir, "hist"))
    local dir_con = readdir(joinpath(dir, hdir))
    runs = unique([d[1:end-10] for d in dir_con])
    #radial_runs = filter(x-> contains(x, "hrp"), runs)
    #cartesian_runs = filter(x-> contains(x, "xyz"), runs)

    for r in runs
        list_h_run = filter(x-> contains(x, r), dir_con)
        println("Summing histograms for run: ", r)
        #sum all histograms
        his_summed = nothing
        ne_pitch_summed = nothing
        E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals = 0, 0, 0, 0, 0, 0
        for file in list_h_run
            println("Processing histogram file: ", file)
            #io = open(joinpath(dir, "hist", file), "r")
            io = open(joinpath(dir, hdir, file), "r")
            E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_i = deserialize(io)
            close(io)

            if his_summed === nothing
                his_summed = his_i
                #ne_pitch_summed = ne_pitch.weights
            else
                his_summed.edges == his_i.edges || error("Histogram edges do not match!")
                his_summed.weights .+= his_i.weights
                #ne_pitch_summed .+= ne_pitch.weights
            end
        end

        #open(joinpath(dir, "hist_summed", r * "_summed.hist"), "w") do io
        open(joinpath(dir, sdir, r * "_summed.hist"), "w") do io
            serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_summed])
        end
    end
end


##
# pitch angle from general runs
# (introducing pitch angle histogram based on pitch angle of primary electron)
# not to be used for delta pitch angle distribution, as making a histogram in pitch angle makes no sense in that case
# use above routine for that delta pitch angle distribution



if !isdir(joinpath(dir, "hist_pitch"))
    mkdir(joinpath(dir, "hist_pitch"))
end

dir_con_raw = filter(x-> contains(x, "90.0deg"), dir_con_raw)
#for file in dir_con_raw
Threads.@threads for file in dir_con_raw   # batch files are independent: start julia with -t N
    #file = dir_con_raw[2]
    println("Processing file: ", file)
    E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, df = load_result(joinpath(dir, file))
    n_electrons = size(filter(x -> x.generation == 1, df), 1)
    if !(n_electrons in [100, 1000])
        println("number of electrons in this batch: ", n_electrons)
    end
    #@assert n_electrons == 1000

    df.E0 = E_ev.(norm.(df.v0))
    df.E_end = E_ev.(norm.(df.v))
    sanity_checks(df)

    ## primary electrons:
    df.alt0 = altitude.(df.r0)
    df.alt_end = altitude.(df.r)
    df_alt0 = filter(:alt0 => x -> x > 599e3, df)

    #choose ending altitude for primary electrons, starting altitude for secondaries:
    df.alt = ifelse.(df.alt0 .> 599e3, df.alt_end, df.alt0)

    #choose ending position for primary electrons, starting position for secondaries:
    df.pos_earth_centered = ifelse.(df.alt0 .> 599e3, df.r, df.r0)
    #if contains(dir, "conic")
        p0 = [0, 0, c.re]
        df.pos = [p - p0 for p in df.pos_earth_centered]
    #elseif contains(dir, "dipole")
    #    error("not implemented yet")
    #else
    #    error("unknown field model")
    #end


    #if contains(dir, "dipole")
    #    error("not implemented yet. phase, rdist calculation need to take gyrocenter into account.")
    #end
    #df.phase = phase_angle.(df.pos)
    #df.rdist = [norm(p[1:2]) for p in df.pos]
    #
    #df.pitch = pitch_angle.(df.v0)
    if contains(dir, "dipole")
        # pitch angle relative to B at the start position (0 = along B, i.e. downward in the northern hemisphere).
        # for a primary, B at r0 and at its gyrocenter differ by ~1e-6 rad. (phase, rdist: not used here)
        df.pitch = [acos(clamp(dot(v, dipole_field_earth(r)) / (norm(v) * norm(dipole_field_earth(r))), -1, 1)) for (v, r) in zip(df.v0, df.r0)]
        # height for the histogram: altitude
        df.z = df.alt
    else
        df.phase = phase_angle.(df.pos)
        df.rdist = [norm(p[1:2]) for p in df.pos]
        df.pitch = pitch_angle.(df.v0)
        df.z = [p[3] for p in df.pos]
    end
    df.pitch_primary = copy(df.pitch)

    pitch = 0.1
    for row in eachrow(df)
        if row.generation == 1
            pitch = row.pitch
        else
            row.pitch_primary = pitch
        end
    end

    pitch_edges = collect(0:1:180) ./ 180 .*pi
    z_edges = collect(80e3:1e3:600e3)

    df_primary = filter(:alt0 => x -> x > 599e3, df)
    ne_pitch = fit(Histogram, df_primary.pitch_primary, pitch_edges)


    #his_pitch = fit(Histogram, ([p[3] for p in df.pos], df.pitch_primary), (z_edges, pitch_edges))
    his_pitch = fit(Histogram, (df.z, df.pitch_primary), (z_edges, pitch_edges))
    open(joinpath(dir, "hist_pitch", "h_pitch_$(file[5:end-4]).hist"), "w") do io
        serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_pitch, ne_pitch])
    end

end



if !isdir(joinpath(dir, "hist_pitch_summed"))
    mkdir(joinpath(dir, "hist_pitch_summed"))
end
dir_con = readdir(joinpath(dir, "hist_pitch"))
runs = unique([d[1:end-10] for d in dir_con])
#radial_runs = filter(x-> contains(x, "hrp"), runs)
#cartesian_runs = filter(x-> contains(x, "xyz"), runs)

for r in runs
    list_h_run = filter(x-> contains(x, r), dir_con)
    println("Summing histograms for run: ", r)
    #sum all histograms
    his_summed = nothing
    ne_pitch_summed = nothing
    E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals = 0, 0, 0, 0, 0, 0
    for file in list_h_run
        println("Processing histogram file: ", file)
        io = open(joinpath(dir, "hist_pitch", file), "r")
        E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_i, ne_pitch = deserialize(io)
        close(io)

        if his_summed === nothing
            his_summed = his_i
            ne_pitch_summed = ne_pitch.weights
        else
            his_summed.edges == his_i.edges || error("Histogram edges do not match!")
            his_summed.weights .+= his_i.weights
            ne_pitch_summed .+= ne_pitch.weights
        end
    end

    open(joinpath(dir, "hist_pitch_summed", r * "_summed.hist"), "w") do io
        serialize(io, [E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, his_summed, ne_pitch_summed])
    end
end
=#

## histograms, summed in memory over all batches of each run (E0, pitch limit)
# Same histograms and output files as the old version (hist_summed, hist_nodrift_summed, hist_pitch_summed), without
# the per-batch files. Runs on several threads (julia -t N): the batches of each run are split into chunks, each task
# adds its chunk into its own histograms (~2 GB for a dipole run), which are then added to the run's total.
# Memory: ~2 GB per thread + ~2 GB per run.

# julia --project=. -t 16 make_histogram.jl

# histogram bins
bins = (
    h = collect(60e3:1e2:300e3),       # altitude, hrp histogram
    r = collect(0:0.5:100),            # distance from the gyrocenter line (vertical: from the axis)
    p = collect(-pi:pi/36:pi),         # phase
    x = collect(-20.5:0.1:20.5),
    y = collect(-20.5:0.1:20.5),
    z = collect(80e3:1e3:600e3),       # intervalls of 1km bc of resolution of atmosphere? => can maybe be updated now. or maybe due to size of histogram?
    pitch = collect(0:1:180) ./ 180 .* pi,
    zp = collect(80e3:1e3:600e3),      # height, pitch histogram
)

"""
    batch_columns(dir, file, gc0) -> (meta, df)

Loads one batch file and adds the columns for the histograms (definitions as in the old per-batch loops):
alt, pos, rdist, phase, (dipole: pos_nodrift, rdist_nodrift, phase_nodrift), z, pitch_primary.
Vertical field: pos relative to [0, 0, re]. Dipole: pos = [east, poleward, altitude], distances from the gyrocenter
line of the primary (gyrocenter_line.jl), with drift (default) and without (_nodrift).
"""
function batch_columns(dir, file, gc0)
    E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals, df = load_result(joinpath(dir, file))
    n_electrons = count(==(1), df.generation)
    n_electrons in (100, 1000) || println("number of electrons in batch ", file, ": ", n_electrons)

    df.E0 = E_ev.(norm.(df.v0))
    df.E_end = E_ev.(norm.(df.v))
    sanity_checks(df)

    df.alt0 = altitude.(df.r0)
    df.alt_end = altitude.(df.r)
    #choose ending altitude / position for primary electrons, starting altitude / position for secondaries:
    df.alt = ifelse.(df.alt0 .> 599e3, df.alt_end, df.alt0)
    df.pos_earth_centered = ifelse.(df.alt0 .> 599e3, df.r, df.r0)

    if contains(dir, "dipole")
        # distance from the gyrocenter line of the primary, perpendicular to B, with the eastward drift of the
        # primary's gyrocenter (collision-free, from its start energy and pitch). phase = atan(x, y) as for the vertical field
        rd, x, y = gyrocenter_line_distances(df, df.pos_earth_centered, gc0; drift = true)
        df.rdist, df.phase = rd, atan.(x, y)
        df.pos = [[xi, yi, a] for (xi, yi, a) in zip(x, y, df.alt)]
        # same, without the drift: distance from the field line through the start gyrocenter
        rd, x, y = gyrocenter_line_distances(df, df.pos_earth_centered, gc0; drift = false)
        df.rdist_nodrift, df.phase_nodrift = rd, atan.(x, y)
        df.pos_nodrift = [[xi, yi, a] for (xi, yi, a) in zip(x, y, df.alt)]
        # pitch angle relative to B at the start position (0 = along B, downward in the northern hemisphere)
        df.pitch = [acos(clamp(dot(v, dipole_field_earth(r)) / (norm(v) * norm(dipole_field_earth(r))), -1, 1)) for (v, r) in zip(df.v0, df.r0)]
        df.z = df.alt
    else
        p0 = [0, 0, c.re]
        df.pos = [p - p0 for p in df.pos_earth_centered]
        df.phase = phase_angle.(df.pos)
        df.rdist = [norm(p[1:2]) for p in df.pos]
        df.pitch = pitch_angle.(df.v0)
        df.z = [p[3] for p in df.pos]
    end

    # pitch angle of the primary for all its electrons (rows: a primary, then its secondaries)
    df.pitch_primary = copy(df.pitch)
    pitch = 0.1
    for row in eachrow(df)
        if row.generation == 1
            pitch = row.pitch
        else
            row.pitch_primary = pitch
        end
    end
    return (; E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals), df
end

# empty histograms of one run, keyed by output folder and name
function empty_histograms(bins, dipole, pitch_run)
    H = Dict{String, Histogram}()
    variants = dipole ? ("hist_summed", "hist_nodrift_summed") : ("hist_summed",)
    for v in variants
        H["$v/h_hrp"] = Histogram((bins.h, bins.r, bins.p))
        H["$v/h_xyz"] = Histogram((bins.x, bins.y, bins.z))
    end
    if pitch_run
        H["hist_pitch_summed/h_pitch"] = Histogram((bins.zp, bins.pitch))
        H["hist_pitch_summed/ne_pitch"] = Histogram((bins.pitch,))
    end
    return H
end

# add one batch to the histograms of its run
function add_batch!(H, df, dipole, pitch_run)
    xyz(pos) = ([p[1] for p in pos], [p[2] for p in pos], [p[3] for p in pos])
    append!(H["hist_summed/h_hrp"], (df.alt, df.rdist, df.phase))
    append!(H["hist_summed/h_xyz"], xyz(df.pos))
    if dipole
        append!(H["hist_nodrift_summed/h_hrp"], (df.alt, df.rdist_nodrift, df.phase_nodrift))
        append!(H["hist_nodrift_summed/h_xyz"], xyz(df.pos_nodrift))
    end
    if pitch_run
        append!(H["hist_pitch_summed/h_pitch"], (df.z, df.pitch_primary))
        append!(H["hist_pitch_summed/ne_pitch"], (df.pitch_primary[df.alt0 .> 599e3],))
    end
    return H
end

dipole = contains(dir, "dipole")
run_key(file) = file[5:end-9]     # "res_2000.0eV_20.0deg_0001.bin" -> "2000.0eV_20.0deg"
runs = unique(run_key.(dir_con_raw))
# pitch histograms only for the runs with isotropic pitch angles up to 90° (as in the old version)
is_pitch_run(r) = contains(r, "90.0deg")

# tasks: chunks of the batches of each run, about 2 per thread
n_chunks = max(1, cld(2 * Threads.nthreads(), length(runs)))
tasks = Tuple{String, Vector{String}}[]
for r in runs
    files_r = filter(f -> run_key(f) == r, dir_con_raw)
    for chunk in Iterators.partition(files_r, cld(length(files_r), n_chunks))
        push!(tasks, (r, collect(chunk)))
    end
end
println(length(dir_con_raw), " batch files, ", length(runs), " runs, ", length(tasks), " tasks, ", Threads.nthreads(), " threads")

totals = Dict{String, Dict{String, Histogram}}()   # run -> histograms
metas = Dict{String, Any}()                         # run -> E0, lim_pitch_deg, seed_value, hmin, hmax, hintervals (of one batch)
lk = ReentrantLock()
n_done = Threads.Atomic{Int}(0)
t_start = time()
Threads.@threads for k in eachindex(tasks)
    r, files = tasks[k]
    H = empty_histograms(bins, dipole, is_pitch_run(r))
    meta = nothing
    for f in files
        meta, df = batch_columns(dir, f, gc0)
        add_batch!(H, df, dipole, is_pitch_run(r))
        n = Threads.atomic_add!(n_done, 1) + 1
        n % 100 == 0 && println(n, " / ", length(dir_con_raw), " batch files, ", round(time() - t_start, digits = 1), " s")
    end
    lock(lk) do
        if haskey(totals, r)
            for (name, h) in H
                merge!(totals[r][name], h)
            end
        else
            totals[r] = H
            metas[r] = meta
        end
    end
end
println("all batches added: ", round(time() - t_start, digits = 1), " s")

# write the summed histograms (same names and contents as the old version)
for r in runs
    m = metas[r]
    for (name, h) in totals[r]
        sdir, hname = splitdir(name)
        hname == "ne_pitch" && continue   # saved together with h_pitch
        isdir(joinpath(dir, sdir)) || mkdir(joinpath(dir, sdir))
        content = [m.E0, m.lim_pitch_deg, m.seed_value, m.hmin, m.hmax, m.hintervals, h]
        hname == "h_pitch" && push!(content, totals[r]["hist_pitch_summed/ne_pitch"].weights)
        open(joinpath(dir, sdir, "$(hname)_$(r)_summed.hist"), "w") do io
            serialize(io, content)
        end
    end
end
println("summed histograms written: ", round(time() - t_start, digits = 1), " s")
