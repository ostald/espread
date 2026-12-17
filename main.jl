include("espread.jl")      # also precompiles the packages once on the main process, before the workers load them
include("util.jl")
include("setup.jl")
#mkdir(res_dir)
resuming = isdir(res_dir)  # res_dir set to an existing run in setup.jl: continue it
mkpath(res_dir)

#automatically commit and save hash in result folder
auto_commit(res_dir, (resuming ? "resume run. " : "save before run. ") * res_dir)
save_commit_hash(res_dir)


using Distributed
prcs = addprocs(nprocesses, env=["JULIA_WORKER_TIMEOUT" => "500"])

#for p in workers()
#    remotecall(include, p, "espread.jl" )
#    sleep(10)
#end
#
#sleep(60)
#@everywhere include("espread.jl")

# load espread.jl on the workers in groups. remotecall_fetch waits until a worker is done and
# re-throws its error, so a worker that fails to load stops the script here instead of failing silently.
# BLAS threads = 1: 200 single-threaded workers already fill the machine.
t_load = @elapsed for group in Iterators.partition(prcs, worker_load_group)
    @sync for p in group
        @async remotecall_fetch(Core.eval, p, Main,
            :(include("espread.jl"); LinearAlgebra.BLAS.set_num_threads(1); nothing))
    end
    println("loaded workers ", first(group), "-", last(group))
end
println("all ", length(prcs), " workers loaded in ", round(t_load / 60, digits = 1), " min")


#global i_proc = 1
#for batch in 1:nbatches
#    for E0 in e_energy
#        @distributed for pitch_lim_deg in pitch_limits_deg
#                @time main(E0,
#                    N_electrons,
#                    alt0,
#                    pitch_lim_deg,
#                    loc_gmag,
#                    loc_geod,
#                    c,
#                    res_dir,
#                    b_model,
#                    nPerGyro;
#                    batch=batch,
#                    pitch_angle_distribution = pitch_angle_distribution)
#                print("E0 = ", E0, "\npitch_lim_deg = ", pitch_lim_deg, "\nbatch = ", batch, "\n\n")
#            #global i_proc = i_proc+1
#        end
#    end
#end

# One flat job list. @distributed gave the jobs to the workers in turn, so with 200 workers and 8 job types
# every worker always got the same (E0, pitch) and the high-energy workers set the end time.
# pmap gives each worker the next job as soon as it is free.
# Order: batch by batch (an interrupted run still has all energies), highest energy first within a batch
# (long jobs early, short ones fill the gaps at the end).
jobs = [(batch, E0, pitch_lim_deg) for pitch_lim_deg in pitch_limits_deg,
                                       E0 in sort(e_energy, rev = true),
                                       batch in 1:nbatches][:]
n_jobs_all = length(jobs)
# skip finished batches (main() renames .partial to .bin only when a batch is complete)
filter!(j -> !isfile(result_file(res_dir, j[2], j[3], j[1])), jobs)
println(n_jobs_all - length(jobs), " of ", n_jobs_all, " jobs already done, ", length(jobs), " to run")

t_run = @elapsed results = pmap(jobs;
        retry_delays = fill(10.0, n_retries),   # rerun a failed job (also on another worker if one died)
        on_error = e -> e,                      # after the last retry: keep the error, go on with the other jobs
        ) do (batch, E0, pitch_lim_deg)
    t = @elapsed main(E0,
        N_electrons,
        alt0,
        pitch_lim_deg,
        loc_gmag,
        loc_geod,
        c,
        res_dir,
        b_model,
        nPerGyro;
        batch = batch,
        pitch_angle_distribution = pitch_angle_distribution)
    println("done: E0 = ", E0, ", pitch_lim_deg = ", pitch_lim_deg, ", batch = ", batch,
            ", ", round(t / 60, digits = 1), " min")
    t
end

# report failed jobs, also in the result folder
failed = [(job, r) for (job, r) in zip(jobs, results) if r isa Exception]
println("\nfinished in ", round(t_run / 3600, digits = 2), " h: ", length(jobs) - length(failed), " jobs ok, ", length(failed), " failed")
if !isempty(failed)
    open(joinpath(res_dir, "failed_jobs.txt"), "a") do io
        for ((batch, E0, pitch_lim_deg), e) in failed
            println(io, "batch = ", batch, ", E0 = ", E0, ", pitch_lim_deg = ", pitch_lim_deg, ": ", sprint(showerror, e))
        end
    end
    println("failed jobs are listed in ", joinpath(res_dir, "failed_jobs.txt"), "; run main.jl again with this res_dir to redo them")
end

rmprocs(prcs)


"""
for i1 in 1:5
    addprocs(1, env=["JULIA_WORKER_TIMEOUT" => "500"])
    remotecall(include, 51+i1, "espread.jl" )
    sleep(10)
end

Distributed.map_pid_wrkr(52)

include("setup.jl")
mkdir(res_dir)
include("espread.jl")
batch = 0
E0 = e_energy[1]
lim_pitch_deg = pitch_limits_deg[1]
@time main(E0, 10, alt0, lim_pitch_deg, loc_gmag, loc_geod, c, res_dir, b_model, nPerGyro)
@profview main(E0, 10, alt0, lim_pitch_deg, loc_gmag, loc_geod, c, res_dir, b_model, nPerGyro)
"""

# kill all workers:
#rmprocs(Distributed.workers(), waitfor = 1)

"""
#for i in workers()
#    w = Distributed.worker_from_id(i)
#    kill(w.config.process, Base.SIGKILL)
#end
"""

# check on silent failure:
# Distributed.worker_from_id(2)
