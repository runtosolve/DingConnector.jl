# A slip that turns after the fastener has yielded: the radial spring and the cyclic form.
include("common.jl")

inputs = fastener(PIN.Δ, PIN.F; damage = true)
s0 = 0.08                                                   # past the first point of the backbone, near its peak (0.096 in)
leg1 = [(s, 0.0) for s in range(0, s0; length = 161)]
leg2 = [(s0 + s * cosd(120), s * sind(120)) for s in range(0, 0.35; length = 701)[2:end]]
path = [leg1; leg2]
arc = [0.0; cumsum(hypot(path[i][1] - path[i-1][1], path[i][2] - path[i-1][2]) for i in 2:length(path))]

radial = drive(inputs, path; cyclic = false)
cyclic = drive(inputs, path; cyclic = true)

fig = Figure(size = (900, 380))
ax1 = Axis(fig[1, 1]; xlabel = "slip x (in)", ylabel = "slip y (in)", title = "Slip path and connector force (cyclic form)", aspect = DataAspect())
lines!(ax1, first.(path), last.(path); color = :gray)
idx = 1:60:length(path)
arrows2d!(ax1, first.(path[idx]), last.(path[idx]), first.(cyclic[idx]) ./ 1.5e4, last.(cyclic[idx]) ./ 1.5e4; color = :steelblue, shaftwidth = 1, tipwidth = 5, tiplength = 6)
ax2 = Axis(fig[1, 2]; xlabel = "slip along the path (in)", ylabel = "force magnitude (lb)", title = "Force along the path")
lines!(ax2, arc, hypot.(first.(radial), last.(radial)); label = "radial spring (cyclic = false)")
lines!(ax2, arc, hypot.(first.(cyclic), last.(cyclic)); label = "cyclic form (cyclic = true)")
vlines!(ax2, [s0]; color = :gray, linestyle = :dash)
axislegend(ax2; position = :rt)
save(joinpath(ASSETS, "slip_path.png"), fig; px_per_unit = 2)
println("slip path: peak force radial ", maximum(hypot(f...) for f in radial), ", cyclic ", maximum(hypot(f...) for f in cyclic), " lb")
