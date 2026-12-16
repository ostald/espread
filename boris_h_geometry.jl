# Explainer figure: geometry of the Boris rotation vector h = q Δt B/(2m), why tan(θ/2) = |h|,
# and why the Boris orbit radius is R_B = r_L √(1+|h|²).
# Panels 1-2 use an exaggerated step (nPerGyro_demo = 6) so the differences are visible.
using CairoMakie, LinearAlgebra

nPerGyro_demo = 6
ωΔt = 2pi/nPerGyro_demo          # exact phase advance per step
hmag = ωΔt/2                     # |h| = ω_c Δt / 2
θ = 2atan(hmag)                  # Boris rotation per step
v⊥ = 1.0                         # velocity units
r_L = 1.0                        # exact gyroradius (length units)
R_B = r_L*sqrt(1 + hmag^2)       # Boris orbit radius = r_L / cos(θ/2)

circ(R; c = (0, 0), n = 300) = (c[1] .+ R .* cos.(range(0, 2pi, n)), c[2] .+ R .* sin.(range(0, 2pi, n)))
arc(R, a0, a1; n = 50) = (R .* cos.(range(a0, a1, n)), R .* sin.(range(a0, a1, n)))
pol(R, a) = (R*cos(a), R*sin(a))

fig = Figure(size = (1650, 640))
Label(fig[0, 1:3], "Boris rotation vector h = qΔtB/(2m): dimensionless, along B, |h| = ω_cΔt/2  (electron: B ⊙ out of page, h ⊗ into page, counter-clockwise gyration)",
    fontsize = 17)

## panel 1: velocity space
ax1 = Axis(fig[1, 1], aspect = DataAspect(), title = "1. velocity space (⟂ B): one step, nPerGyro = $(nPerGyro_demo)",
    xlabel = "v / v⊥", ylabel = "v / v⊥")
hidespines!(ax1); hidedecorations!(ax1, label = false)
lines!(ax1, circ(v⊥)..., color = :gray80, linestyle = :dash)
a_m, a_p = pi/2 - θ/2, pi/2 + θ/2            # v− and v+ symmetric about the vertical
a_ex = a_m + ωΔt                              # exact rotation
vm, vp, vex = pol(v⊥, a_m), pol(v⊥, a_p), pol(v⊥, a_ex)
bis = ((vm[1] + vp[1])/2, (vm[2] + vp[2])/2)
arrows2d!(ax1, [0, 0, 0], [0, 0, 0], [vm[1], vp[1], vex[1]], [vm[2], vp[2], vex[2]],
    color = [:gray40, :black, :darkorange], shaftwidth = 2.5)
arrows2d!(ax1, [0], [0], [bis[1]], [bis[2]], color = :royalblue, shaftwidth = 3)
arrows2d!(ax1, [vm[1]], [vm[2]], [vp[1] - vm[1]], [vp[2] - vm[2]], color = :crimson, shaftwidth = 3)
lines!(ax1, arc(0.35, pi/2, a_p)..., color = :black)
lines!(ax1, arc(0.5, a_m, a_ex)..., color = :darkorange, linestyle = :dash)
text!(ax1, pol(0.42, (pi/2 + a_p)/2)..., text = "θ/2", align = (:center, :center), fontsize = 15)
text!(ax1, pol(0.52, a_ex + 0.12)..., text = "exact rotation\nω_cΔt = 2|h| ", color = :darkorange, align = (:right, :center), fontsize = 14)
text!(ax1, vm..., text = " v₋ = v_{k−1/2}", align = (:left, :top), fontsize = 15, color = :gray40)
text!(ax1, vp..., text = "v₊ = v_{k+1/2}", align = (:right, :bottom), offset = (-6, 2), fontsize = 15)
text!(ax1, 0, 0, text = "(v₊+v₋)/2, length v⊥cos(θ/2)", align = (:center, :top), offset = (0, -8), fontsize = 14, color = :royalblue)
text!(ax1, 0, vm[2], text = "v₊ − v₋\nlength 2v⊥sin(θ/2)", align = (:center, :bottom), offset = (0, 6), fontsize = 14, color = :crimson)
text!(ax1, 0, 0, text = "⊗ h", align = (:right, :bottom), offset = (-6, 2), fontsize = 16)
text!(ax1, -1.15, -0.45, fontsize = 14, align = (:left, :top), text =
    "Boris (time-centred) update:\n  v₊ − v₋ = (v₊ + v₋) × h\n" *
    "h ⟂ (v₊+v₋), so lengths:\n  2v⊥ sin(θ/2) = 2v⊥ cos(θ/2)·|h|\n" *
    "⇒ tan(θ/2) = |h|   (v⊥ cancels:\n     h only turns the velocity)\n" *
    "θ = 2 atan(|h|) < 2|h| = ω_cΔt")
limits!(ax1, -1.25, 1.25, -1.35, 1.25)

## panel 2: position space
ax2 = Axis(fig[1, 2], aspect = DataAspect(), title = "2. position space (⟂ B): $(nPerGyro_demo) steps, positions on a circle of radius R_B",
    xlabel = "x / r_L", ylabel = "y / r_L")
hidespines!(ax2); hidedecorations!(ax2, label = false)
lines!(ax2, circ(r_L)..., color = :darkorange, linestyle = :dash, label = "exact orbit, r_L = v⊥/ω_c")
lines!(ax2, circ(R_B)..., color = :gray60, label = "Boris orbit, R_B = r_L√(1+|h|²)")
φ0 = -pi/2
φs = φ0 .+ (0:nPerGyro_demo) .* θ
P = [pol(R_B, φ) for φ in φs]
for k in 1:nPerGyro_demo
    arrows2d!(ax2, [P[k][1]], [P[k][2]], [P[k+1][1] - P[k][1]], [P[k+1][2] - P[k][2]], color = :black, shaftwidth = 2)
end
scatter!(ax2, first.(P), last.(P), color = :black, markersize = 9, label = "r_k  (chords r_{k+1} − r_k = v_{k+1/2}Δt)")
scatter!(ax2, [0], [0], marker = :cross, markersize = 14, color = :black)
text!(ax2, 0, 0, text = "gyrocenter ", align = (:right, :top), offset = (-4, -4), fontsize = 14)
# tangent (v̄) at r_1 and the radius to it
j = 2
lines!(ax2, [0, P[j][1]], [0, P[j][2]], color = :gray40)
text!(ax2, (P[j][1]/2, P[j][2]/2)..., text = "R_B", align = (:right, :bottom), fontsize = 15, color = :gray40)
tdir = (-sin(φs[j]), cos(φs[j]))
L = R_B*2*sin(θ/2)*cos(θ/2)  # |v̄|Δt = v⊥Δt cos(θ/2)
arrows2d!(ax2, [P[j][1]], [P[j][2]], [L*tdir[1]], [L*tdir[2]], color = :royalblue, shaftwidth = 3)
text!(ax2, P[j][1], P[j][2], text = "v̄Δt = (v₋+v₊)Δt/2\ntangent at r_k", fontsize = 14, offset = (14, -6),
    color = :royalblue, align = (:left, :top))
# the step chord and its angle
lines!(ax2, [0, P[j+1][1]], [0, P[j+1][2]], color = :gray80)
lines!(ax2, arc(0.3, φs[j], φs[j+1])..., color = :black)
text!(ax2, pol(0.4, (φs[j] + φs[j+1])/2)..., text = "θ", fontsize = 15, align = (:center, :center))
text!(ax2, P[end]..., text = " after $(nPerGyro_demo) steps:\n $(round(nPerGyro_demo*θ, digits = 2)) rad, not 2π", fontsize = 14,
    align = (:left, :bottom))
text!(ax2, -1.6, 1.55, fontsize = 14, align = (:left, :top), text =
    "chord = v⊥Δt = 2 R_B sin(θ/2)\nΔt = 2|h|/ω_c = 2 tan(θ/2)/ω_c\n⇒ R_B = r_L / cos(θ/2) = r_L √(1+|h|²)\n" *
    "|v̄| = v⊥cos(θ/2)  ⇒  gc formula needs ×(1+|h|²)")
axislegend(ax2, position = :rb, framevisible = false, labelsize = 13)
limits!(ax2, -1.65, 2.3, -1.65, 1.6)

## panel 3: size of the errors vs nPerGyro
ax3 = Axis(fig[1, 3], xscale = log10, yscale = log10, xlabel = "nPerGyro (steps per gyration)",
    ylabel = "relative error", title = "3. size of the Boris errors", xticks = [5, 10, 20, 50, 100, 200])
n = 10 .^ range(log10(4), log10(200), 200)
hh = pi ./ n
lines!(ax3, n, 1 .- 2 .* atan.(hh) ./ (2 .* hh), color = :darkorange, linewidth = 2.5,
    label = "rotation per step: 1 − θ/(ω_cΔt)")
lines!(ax3, n, sqrt.(1 .+ hh.^2) .- 1, color = :gray40, linewidth = 2.5, label = "orbit radius: R_B/r_L − 1")
h20 = pi/20
scatter!(ax3, [20, 20], [1 - atan(h20)/h20, sqrt(1 + h20^2) - 1], color = :black, markersize = 10)
vlines!(ax3, [20], color = :black, linestyle = :dot)
text!(ax3, 20, 1 - atan(h20)/h20, text = "$(round(100*(1 - atan(h20)/h20), digits = 2))%", align = (:right, :top), offset = (-6, -4), fontsize = 14)
text!(ax3, 20, sqrt(1 + h20^2) - 1, text = " $(round(100*(sqrt(1 + h20^2) - 1), digits = 2))%", align = (:left, :bottom), fontsize = 14)
text!(ax3, 20, 2e-4, text = " nPerGyro = 20\n (this code)", align = (:left, :bottom), fontsize = 14)
axislegend(ax3, position = :rt, framevisible = false, labelsize = 13)

colsize!(fig.layout, 3, Relative(0.27))
mkpath("figures")
save("figures/boris_h_geometry.png", fig)
println("saved figures/boris_h_geometry.png")
fig