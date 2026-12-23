# Shared by the example scripts: two Pinching4 calibrations and a plotting theme.
using DingConnector, CairoMakie
import Pinching4Model

"Pinching4 inputs from a symmetric four-point backbone (slips `Δ`, forces `F`), with or without damage."
function fastener(Δ, F; damage = false)
    pinch = (0.7625, 0.0767, 0.0693)                       # rDisp, rForce, uForce
    g = damage ? (0.3, 0.2, 0.1, 0.1, 0.5) : (0.0, 0.0, 0.0, 0.0, 0.0)
    return Pinching4Model.Inputs(Float64[], "energy", Δ..., (-).(Δ)..., F..., (-).(F)..., pinch..., pinch...,
        g..., g..., g..., damage ? 10.0 : 0.0)
end

# Example calibrations (slip in inches, force in pounds) of a power-actuated pin through 22 gauge sheet
# and of a #12 sidelap screw, of the kind used in steel deck diaphragm models.
const PIN = (Δ = [0.0004951, 0.0961536, 0.1651276, 0.6699982], F = [776.850, 1942.126, 1553.701, 631.717])
const SCREW = (Δ = [0.0069335, 0.1777538, 0.2383523, 0.5770474], F = [285.482, 713.704, 570.963, 142.741])

const ASSETS = joinpath(@__DIR__, "..", "docs", "assets")
set_theme!(theme_light(); fontsize = 14, Lines = (linewidth = 2,))

"Drive one connector along a slip path (pairs of in-plane slips of node j), committing each point."
function drive(inputs, path; cyclic = false, track = true)
    set = ConnectorSet([Connector((1, 2), (3, 4), inputs)]; cyclic)
    u = zeros(4); f = Vector{NTuple{2,Float64}}(undef, length(path))
    for (n, (sx, sy)) in enumerate(path)
        u[3] = sx; u[4] = sy
        r = connector_residual!(zeros(4), set, u)
        f[n] = (r[3], r[4])
        commit_connectors!(set, u; track)
    end
    return f
end
