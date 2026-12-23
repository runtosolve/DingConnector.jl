# A fastener pulled in different directions: the force follows the Pinching4 backbone and acts along the slip.
include("common.jl")

inputs = fastener(PIN.Δ, PIN.F)
slip = range(0, PIN.Δ[end]; length = 400)

fig = Figure(size = (900, 380))
ax1 = Axis(fig[1, 1]; xlabel = "slip (in)", ylabel = "force (lb)", title = "Backbone")
lines!(ax1, slip, backbone(inputs, slip); label = "pin")
lines!(ax1, slip, backbone(fastener(SCREW.Δ, SCREW.F), slip); label = "screw")
axislegend(ax1; position = :rt)

ax2 = Axis(fig[1, 2]; xlabel = "force x (lb)", ylabel = "force y (lb)", title = "Force on node j for slips in six directions", aspect = DataAspect())
for θ in range(0, 2π; length = 7)[1:6]
    f = drive(inputs, [(s * cos(θ), s * sin(θ)) for s in slip])
    lines!(ax2, first.(f), last.(f); color = :steelblue)
    scatter!(ax2, [first(f[end])], [last(f[end])]; color = :steelblue, markersize = 8)
end
save(joinpath(ASSETS, "monotonic.png"), fig; px_per_unit = 2)
println("monotonic: peak force ", maximum(hypot(f...) for f in drive(inputs, [(s, 0.0) for s in slip])), " lb")
