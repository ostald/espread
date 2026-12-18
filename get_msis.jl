using SatelliteToolboxAtmosphericModels
using SatelliteToolboxBase
using PCHIPInterpolation: Interpolator
using StaticArrays
# Load space weather indices (F10.7, Ap) from a local copy of Celestrak's SW-All.csv,
# so nothing is downloaded. MSIS only needs the Celestrak set, not JB2008.
# To refresh: download https://celestrak.org/SpaceData/SW-All.csv into data/
SpaceIndices.init(SpaceIndices.Celestrak; filepaths = [joinpath(@__DIR__, "data", "SW-All.csv")])

function msis(times, heights, lats, longs)
    jdate = [date_to_jd(tt...) for tt in times]
    atm = [AtmosphericModels.nrlmsise00(
            jd,         # Julian Day
            h,          # Altitude [m]
            lat,         # Latitude [rad]
            long          # Longitude [rad]
            ) for jd in jdate, h in heights, lat in lats, long in longs];
    return atm
end

function atmospheric_model(times, heights, lats, longs)
    atm_matrix = msis(times, heights, lats, longs)[:]
    nN2 = [a.N2_number_density for a in atm_matrix]
    nO2 = [a.O2_number_density for a in atm_matrix]
    nO  = [a.O_number_density  for a in atm_matrix]
    nHe = [a.He_number_density for a in atm_matrix]
    """
    pn = propertynames(atm[1])
    atm = [getproperty(a, p) for a in atm_matrix, p in pn]  

    f = Figure()
    ax = Axis(f[1, 1], xscale=log10)
    for p in pn
        lines!([getproperty(a, p) for a in atm], hmsis, label=string(p))
    end
    axislegend()
    """ 

    # interpolate atmospheric desnities
    #    can we make a rather simple one, 
    #    fitting a low order polynom to the lig(density)? 
    #    should eb faster than pchipinterpolation
    nN2_ip(hh) = exp(Interpolator(heights, log.(nN2))(hh))
    nO2_ip(hh) = exp(Interpolator(heights, log.(nO2))(hh))
    nO_ip(hh)  = exp(Interpolator(heights, log.(nO))(hh))
    nHe_ip(hh) = exp(Interpolator(heights, log.(nHe))(hh))
    densities(hh) = [nN2_ip(hh), nO2_ip(hh), nO_ip(hh), nHe_ip(hh)]
    return densities
    """
    f, ax, lin = scatter(nO, heights, axis=(xscale=log10,),)
    lines!(nO_ip.(80e3:0.1e3:600e3), 80e3:0.1e3:600e3)
    """
end


function atmospheric_model_fast(times, heights, lats, longs)
    atm_matrix = msis(times, heights, lats, longs)[:]
    nN2 = [a.N2_number_density for a in atm_matrix]
    nO2 = [a.O2_number_density for a in atm_matrix]
    nO  = [a.O_number_density  for a in atm_matrix]
    nHe = [a.He_number_density for a in atm_matrix]
    return stack([nN2, nO2, nO, nHe])
#    return stack([nN2, nO2, nO])
end
"""
function consolidate_msis(atm)
    #function to consolidate results of msis() when called with lists as inputs
    # takes matrix of msis results (atm) and iterates through them, extracting all properties
    # and creates a new model, with the same properties, that contain matrices 
    pn = propertynames(atm[1])
    for a in atm
        for p in pn
            getproperty(a, p)
        end
    end
"""

function make_densityf(hmin, hmax, hintervals, loc_geod)
    hmsis = hmin:hintervals:hmax
    atm = Float64.(atmospheric_model_fast([[2020, 12, 12, 18, 0, 0]], hmsis, loc_geod[1], loc_geod[2]))
    # one SVector per altitude row (length = number of species, read from atm, so 3 or 4 species both work):
    # densityf returns a stored row instead of creating a new array with atm[i, :] at every call (every time step).
    atm_rows = [SVector{size(atm, 2)}(row) for row in eachrow(atm)]
    return densityf_fast(alt) = atm_rows[round(Int, (alt-hmin)/hintervals+1)]
end


"""
hmsis = 80e3:1e3:600e3
loc_geod_deg = [69.58, 19.23]
loc_geod = loc_geod_deg ./ 180 * pi

atm = msis([[2020, 12, 12, 18, 0, 0]], hmsis, loc_geod[1], loc_geod[2])
f, ax, l = lines([(#a.N_number_density + 
    a.O_number_density + 
    #a.Ar_number_density  
    a.N2_number_density +  
    a.O2_number_density  
    #a.H_number_density 
    #a.He_number_density
    )/ 
    (a.N2_number_density + 
    a.O2_number_density + 
    a.O_number_density + 
    a.N_number_density + 
    a.aO_number_density + 
    a.Ar_number_density + 
    a.H_number_density + 
    a.He_number_density) for a in atm][:], hmsis/1e3)
    xlims!(0.95, 1)
display(f)

lines([(a.Ar_number_density 
    )/ 
    (a.N2_number_density + 
    a.O2_number_density + 
    a.O_number_density + 
    a.N_number_density + 
    a.aO_number_density + 
    a.Ar_number_density + 
    a.H_number_density + 
    a.He_number_density) for a in atm][:], hmsis/1e3)


lines([(a.He_number_density 
    )/ 
    (a.N2_number_density + 
    a.O2_number_density + 
    a.O_number_density + 
    a.N_number_density + 
    a.aO_number_density + 
    a.Ar_number_density + 
    a.H_number_density + 
    a.He_number_density) for a in atm][:], hmsis/1e3)


fig, ax, l = lines([a.O_number_density 
    for a in atm][:], hmsis/1e3, label = "O",
    color = "red",
    axis = (xscale = log10,
        xlabel = "Density [m⁻³]",
        ylabel = "Height [km]",
        ),
    )
lines!([a.N2_number_density 
    for a in atm][:], hmsis/1e3, label = "N₂")
lines!(1e10, 100)
lines!([a.O2_number_density 
    for a in atm][:], hmsis/1e3, label = "O₂")
lines!([a.H_number_density 
    for a in atm][:], hmsis/1e3, label = "H")
lines!([a.He_number_density 
    for a in atm][:], hmsis/1e3, label = "He")
axislegend(ax)
display(fig)
save("figures/atmosphere2.png", fig, px_per_unit = 3.3)
"""