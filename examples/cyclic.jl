# Cyclic slip along a line with growing amplitude: the pinched hysteresis of Pinching4 with damage.
include("common.jl")

inputs = fastener(PIN.Δ, PIN.F; damage = true)
amplitudes = [0.003, 0.02, 0.06, 0.12, 0.3]
turning = [0.0; reduce(vcat, [[a, -a, a, -a] for a in amplitudes]); 0.0]
slip = reduce(vcat, [collect(range(turning[i], turning[i + 1]; length = 301))[2:end] for i in 1:length(turning)-1])

# the connector, with the slip on a line at 35° to the x axis, against the uniaxial Pinching4 spring
α = deg2rad(35)
f = drive(inputs, [(s * cos(α), s * sin(α)) for s in slip]; cyclic = true)
along = [fx * cos(α) + fy * sin(α) for (fx, fy) in f]
state = Pinching4State(inputs)
uniaxial = [(F = first(trial!(state, s)); commit!(state); F) for s in slip]

fig = Figure(size = (900, 380))
ax1 = Axis(fig[1, 1]; xlabel = "slip along the line (in)", ylabel = "force along the line (lb)", title = "Connector (cyclic = true) on a line at 35°")
lines!(ax1, slip, along; label = "connector")
lines!(ax1, slip, uniaxial; color = :black, linestyle = :dash, linewidth = 1, label = "uniaxial Pinching4")
axislegend(ax1; position = :lt)
ax2 = Axis(fig[1, 2]; xlabel = "step", ylabel = "slip (in)", title = "Slip history")
lines!(ax2, slip; color = :gray)
save(joinpath(ASSETS, "cyclic.png"), fig; px_per_unit = 2)
println("cyclic: largest difference from the uniaxial response ", maximum(abs.(along .- uniaxial)), " lb")
