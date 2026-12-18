using LinearAlgebra
using StaticArrays
include("constants.jl")

"""
k0 = μ0 m / 4π [Tm3 = Nm2/A]
m [Am2]: dipole moment (strength of the dipole)
μ0 = 4π 1e-7 N/A2: vacuum permeability
For the Earth's dipole:
k0 = 8e15 Tm3
"""

function make_convergent_vertical_field_demo(c)
    c1 = 8.22e15 #Tm3      c1 = mu_0 m / 4 pi ≈ m * 1e-7; m - magnetic dipole moment 8.22e22
    #z0 = (c.re + 80e3) #z0 at 80km above earth radius
    #dBdz = -6*c1 / z0^4                                
    function convergent_vertical_field!(B, p)
        z0 = p[3]
        dBdz = -6*c1 / z0^4                                
        B[1] = 1/2 * p[1] * dBdz
        B[2] = 1/2 * p[2] * dBdz
        B[3] = -c1*2 / p[3]^3 
        nothing
    end

    function convergent_vertical_field(p)
        z0 = p[3]
        dBdz = -6*c1 / z0^4 
        B = [1/2 * p[1] * dBdz, 
             1/2 * p[2] * dBdz,
             -c1*2 / p[3]^3 ]
        return B
    end
    return convergent_vertical_field!, convergent_vertical_field
end


const convergent_vertical_field_demo!, convergent_vertical_field_demo = make_convergent_vertical_field_demo(c)
"""
zz = c.re .+ [0, 100, 200, 300, 400, 500, 600].*1e3 #.+ 500e3
yy = [-20, -10, 0, 10, 20.0] 
using WGLMakie
p = [Point3([0, y, z]) for y in yy for z in zz]
v = Vec3.(convergent_vertical_field_demo.(p))
s = sqrt.(dot.(v, transpose.(v))).*1e6
cm = Makie.to_colormap(Reverse(:viridis))[40:end-40]
fig, ax, arr = arrows2d(Point2.([[pp[2], pp[3]/1e3 - c.re/1e3] for pp in p]),
    Point2.([[pp[2], pp[3]/1e3] for pp in v]), 
    lengthscale = 1e9/1.5, 
    color = s, 
    align = :center, 
    colormap = cm,
    #axis=(type=Axis3, azimuth = 0, elevation = 0),
    axis = (xlabel = "Horizontal Distance [m]", 
        ylabel = "Altitude [km]")
    )
#arr.colorrange = (maximum(s), minimum(s))
Colorbar(fig[1, 2], arr, label = "Magnetic Field [mT]")#, flipaxis = true)
fig
save("figures/conicB.png", fig)
"""

function make_convergent_vertical_field(c)
    c1 = 8.22e15 #Tm3      c1 = mu_0 m / 4 pi ≈ m * 1e-7
#    z0 = (c.re + 80e3) #z0 at 80km above earth radius
#    dBdz = -6*c1 / z0^4
    function convergent_vertical_field!(B, p)
        z0 = p[3]
        dBdz = -6*c1 / z0^4 
        B[1] = 1/2 * p[1] * dBdz
        B[2] = 1/2 * p[2] * dBdz
        B[3] = -c1*2 / p[3]^3 
        nothing
    end

    function convergent_vertical_field(p)
        z0 = p[3]
        dBdz = -6*c1 / z0^4 
        B = [1/2 * p[1] * dBdz, 
             1/2 * p[2] * dBdz,
             -c1*2 / p[3]^3 ]
        return B
    end
    return convergent_vertical_field!, convergent_vertical_field
end

const convergent_vertical_field!, convergent_vertical_field = make_convergent_vertical_field(c)



function dipole_field_earth!(B, p)
    vm = @SVector [0, 0, -8.22e15] # Tm3
    dipole_field!(B, p, vm)
    nothing
end

function dipole_field!(B, p, vm)
    # component loop: same operations in the same order as the broadcast line below (bit-identical results),
    # but no temporary arrays (the broadcast created 4 per call, i.e. per time step): 107 ns -> 44 ns
    r = norm(p)
    dp = dot(p, vm)
    rm5 = 1/r^5
    r2 = r^2
    for k in eachindex(B)
        B[k] = rm5 * (3 * p[k] * dp - vm[k] * r2)
    end
    #B .= 1/r^5 * (3* p * dot(p, vm) - vm * r^2)
    nothing
end

"""
B = @MArray zeros(Float64, 3)
p = @MArray rand(3)
@btime dipole_field_earth!(B, p)
"""



"""

function make_dipole_field_earth()
    vm = [0, 0, -8.22e15] # Tm3
    function dipole_field_earth!(B::Vector{Float64}, p::Vector{Float64})
        dipole_field!(B, p, vm)
        nothing
    end
    return dipole_field_earth!
end

"""

function dipole_field_earth(p::Vector{Float64})
    vm = [0, 0, -8.22e15] # Tm3
    return dipole_field(p, vm)
end


function dipole_field(p::Vector{Float64}, vm::Vector{Float64})
    #so far the fastest!
    r = norm(p)
    B = 1/r^5 * (3* p * dot(p, vm) - vm * r^2)
    return B
end

"""
    dipole_fieldline_distance_to_surface(r, gc0, re)

Arc length [m] along the dipole field line through `gc0` (field line r = L cos²λ,
centred dipole along z) from the surface (radius `re`) up to radius `r`, in the
hemisphere of `gc0`. Positions near the line (e.g. a gyrating particle) are mapped
onto it at the same radius.
Arc length: ds = L cosλ sqrt(1 + 3 sin²λ) dλ, integrated with x = √3 sinλ:
s(λ) = L/(2√3) * (x sqrt(1+x²) + asinh(x)).
"""
function dipole_fieldline_distance_to_surface(r, gc0, re)
    sλ0 = gc0[3] / norm(gc0)
    L = norm(gc0) / (1 - sλ0^2)                    # r = L cos²λ
    s(sλ) = (x = sqrt(3) * abs(sλ); L / (2*sqrt(3)) * (x*sqrt(1 + x^2) + asinh(x)))
    sλ_surf = sqrt(1 - re/L)
    sλ_r = sqrt(1 - r/L)
    return s(sλ_surf) - s(sλ_r)
end


"""

function dipole_field_(p, vm)
    # p - point to calculate the magnetic field
    # vm - moment vector for the magnetic field orientation
    #       8.22e15 Tm3 for earth
    #       vm = [0, 0, vm_z] with vm_z = mu_0 m / 4 pi ≈ m * 1e-7
    #           with m - magnetic dipole moment, m = 8.22e22 Am-2 for earth

    #returns B - magnetic field vector
    #               at point p
    #               of a magnetic moment vm
    #               assuming vm is at origin coordinate system

    r = norm(p)
    dipole = [
        3*p[1]^2 - r^2  3*p[1]*p[2]     3*p[1]*p[3];
        3*p[1]*p[2]     3*p[2]^2 - r^2  3*p[2]*p[3];
        3*p[1]*p[3]     3*p[2]*p[3]     3*p[3]^2 - r^2
        ]
    B = 1/r^5 * dipole * vm
    return B
end

#B = Vector{Float64}(undef, 3)

function dipole_field!(B::Vector{Float64}, p::Vector{Float64}, vm::Vector{Float64})
    #so far the fastest!
    r = norm(p)
    B .= 1/r^5 * (3* p * dot(p, vm) - vm * r^2) 
    nothing
end

using BenchmarkTools
# With normal vectors
B = zeros(3)
vm = [0, 0, -8.22e15] # Tm3
p = rand(3)
r = norm(p)
@btime dipole_field(p, vm)      # 219ns
@btime dipole_field(r, p, vm)   # 236ns
@btime dipole_field!(B, r, p, vm)   # 235ns
@btime dipole_field!(B, p, vm)      # 218ns

using StaticArrays
# With static arrays/vectors
B = @MArray zeros(3)
vm = @MArray [0, 0, -8.22e15] # Tm3
p = @MArray rand(3)
r = norm(p)
@btime dipole_field(p, vm)      # 40ns
@btime dipole_field(r, p, vm)   # 41ns
@btime dipole_field!(B, r, p, vm)   #36ns
@btime dipole_field!(B, p, vm)      # 34ns


function dipole_field4(p, vm)

    r = norm(p)
    B = 1/r^5 * (3* p * dot(p, vm)) - vm / r^3

    return B
end

function dipole_field2(p, vm)
    #half as fast :(
    r = norm(p)
    dipole = Hermitian([
        p[1]^2 - r^2  p[1]*p[2]     p[1]*p[3];
        0             p[2]^2 - r^2  p[2]*p[3];
        0             0             p[3]^2 - r^2
        ])
    B = 1/r^5 * 3 * dipole * vm
    return B
end
"""
