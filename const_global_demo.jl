# Minimal example: why a function stored in a non-const global variable is slow,
# and how `const` fixes it. Same pattern as E_ev in constants.jl.
#
# run: julia --project=. const_global_demo.jl

using BenchmarkTools
using InteractiveUtils: @code_warntype

const c = (me = 9.10938356e-31, qe = 1.6021766208e-19, re = 6378e3)

function makeE_ev(c)
    function E_ev(v_abs::Float64)
        return v_abs^2 * c.me / (2 * c.qe)
    end
    return E_ev
end

E_ev_global      = makeE_ev(c)   # as in constants.jl now: non-const global
const E_ev_const = makeE_ev(c)   # fix 1: const global

# fix 2: no global variable at all. A named function is always constant, and including the file again
# just replaces the method (no const redefinition). `let` copies the values out of the global c, so the
# function never reads c (that would be slow again). `global` makes the function visible outside the let.
#let me = c.me, qe = c.qe
#    global function E_ev_let(v_abs::Float64)
#        return v_abs^2 * me / (2 * qe)
#    end
#end

function E_ev_let(v_abs::Float64)
    return v_abs^2 * c.me / (2 * c.qe)
end

# a loop like the mover: call the function once per step and keep using the result
function sum_energy_global(vs)
    s = 0.0
    for v in vs
        Ekin = E_ev_global(v)    # Julia can't know what E_ev_global is -> look-up at run time, Ekin::Any
        s += Ekin
    end
    return s
end

function sum_energy_const(vs)
    s = 0.0
    for v in vs
        Ekin = E_ev_const(v)     # known function -> compiled directly (even inlined), Ekin::Float64
        s += Ekin
    end
    return s
end

function sum_energy_let(vs)
    s = 0.0
    for v in vs
        Ekin = E_ev_let(v)       # named function -> compiled directly, Ekin::Float64
        s += Ekin
    end
    return s
end

vs = rand(10^6) .* 3e7          # 10^6 electron speeds [m/s]
@assert sum_energy_global(vs) == sum_energy_const(vs) == sum_energy_let(vs)   # same result

println("non-const global (current constants.jl):")
@btime sum_energy_global($vs)
println("fix 1, const global:")
@btime sum_energy_const($vs)
println("fix 2, named function reading the const c:")
@btime sum_energy_let($vs)

# what the compiler sees: look for ::Any (printed in red) in the first one
println("\n==== @code_warntype sum_energy_global(vs) ====")
@code_warntype sum_energy_global(vs)
println("\n==== @code_warntype sum_energy_const(vs) ====")
@code_warntype sum_energy_const(vs)
println("\n==== @code_warntype sum_energy_let(vs) ====")
@code_warntype sum_energy_let(vs)


# ---- same comparison for v_abs and altitude (the other two functions in constants.jl) ----
using LinearAlgebra: norm

function make_v_abs(c)
    function v_abs(E_ev::Float64)
        return sqrt(E_ev * c.qe * 2 / c.me)
    end
    return v_abs
end

function make_altitude(c)
    function altitude(r::Vector{Float64})
        return norm(r) - c.re
    end
    return altitude
end

v_abs_global      = make_v_abs(c)      # as in constants.jl now: non-const global
const v_abs_const = make_v_abs(c)      # fix 1: const global
function v_abs_named(E_ev::Float64)     # fix 2: named function reading the const c
    return sqrt(E_ev * c.qe * 2 / c.me)
end

altitude_global      = make_altitude(c)
const altitude_const = make_altitude(c)
function altitude_named(r::Vector{Float64})
    return norm(r) - c.re
end

function sum_v_global(Es)
    s = 0.0
    for E in Es
        s += v_abs_global(E)
    end
    return s
end
function sum_v_const(Es)
    s = 0.0
    for E in Es
        s += v_abs_const(E)
    end
    return s
end
function sum_v_named(Es)
    s = 0.0
    for E in Es
        s += v_abs_named(E)
    end
    return s
end

function sum_alt_global(rs)
    s = 0.0
    for r in rs
        s += altitude_global(r)
    end
    return s
end
function sum_alt_const(rs)
    s = 0.0
    for r in rs
        s += altitude_const(r)
    end
    return s
end
function sum_alt_named(rs)
    s = 0.0
    for r in rs
        s += altitude_named(r)
    end
    return s
end

Es = rand(10^6) .* 1e4                                  # 10^6 energies [eV]
rs = [c.re .+ rand(3) .* 1e6 for _ in 1:10^6]          # 10^6 positions [m], as Vector{Float64} like in the mover
@assert sum_v_global(Es) == sum_v_const(Es) == sum_v_named(Es)
@assert sum_alt_global(rs) == sum_alt_const(rs) == sum_alt_named(rs)

println("\nv_abs, non-const global:")
@btime sum_v_global($Es)
println("v_abs, fix 1, const global:")
@btime sum_v_const($Es)
println("v_abs, fix 2, named function reading the const c:")
@btime sum_v_named($Es)

println("\naltitude, non-const global:")
@btime sum_alt_global($rs)
println("altitude, fix 1, const global:")
@btime sum_alt_const($rs)
println("altitude, fix 2, named function reading the const c:")
@btime sum_alt_named($rs)
